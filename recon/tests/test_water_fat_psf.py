"""Synthetic tests of the water/fat two-PSF mode (utils/water_fat_psf.py and its CLI integration)."""

import argparse
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import nibabel as nib
import numpy as np
import pypulseq as pp
from scipy import ndimage
import torch

import recon_wave_tse_from_twix_nifti as cli
from utils.mb2_cg_sense_wave import cg_sense_mb2_wave_2d, mb2_wave_adjoint, mb2_wave_forward
from utils.water_fat_psf import (
    fat_frequency_hz, fat_region_from_masks, gradient_at, head_mask, local_vertex, offset_grid_m,
    predicted_fat_offsets_m, select_offset, slice_select_gradients,
)

NX, NX_OS, NY, NCOIL = 32, 96, 64, 8
TRUE_FAT_OFFSET_M = 2e-3


def toy_scan():
    """Return the meta, calibration encoding and PSF fit of a toy MB2 z-Wave scan.

    One SMS group of two slices at -30 and +30 mm, 1 mm in-plane pixels, a
    y-sine Wave of about 20 rad over the FOV and a z-cosine Wave of 0.25 rad
    per mm of slice coordinate, so that a 2 mm fat displacement leaves
    replicas of about a quarter of the fat signal.

    Returns:
        tuple: ``(meta, cal_encoding, psf_fit)`` in the layout of the CLI.
    """
    meta = {"Nx": NX, "Ny": NY, "Nx_os": NX_OS, "Nslices": 2, "fov": [.032, .064], "psfFovZ": .16,
            "slicePositions": np.array([-.03, .03])}
    kx = np.arange(NX_OS)
    cal_encoding = {"delta_y": 100 * np.sin(2 * np.pi * 3 * kx / NX_OS),
                    "delta_z": 40 * np.cos(2 * np.pi * 3 * kx / NX_OS)}
    psf_fit = {key: np.zeros(NX_OS) for key in ("a_processed", "b_processed", "c_processed")}
    return meta, cal_encoding, psf_fit


def toy_group(seed=5, noise=1e-3):
    """Return group terms with water and fat at the true offset, the fat region and the truth.

    Water fills an ellipse; fat fills a ring around it (the fat region) and
    is encoded with the PSF of the slice coordinate moved by
    ``TRUE_FAT_OFFSET_M``. MB2 with Ry 2 and a FOV/2 CAIPI shift.

    Returns:
        tuple: ``(terms, region, truth)``; ``region`` is boolean (Nx, Ny,
        physical slice), ``truth`` complex64 (band, Nx_os, Ny).
    """
    meta, cal_encoding, psf_fit = toy_scan()
    rng = np.random.default_rng(seed)
    x, y = np.mgrid[:NX, :NY] / np.array([NX, NY])[:, None, None]
    sens = np.zeros((2, NCOIL, NX_OS, NY), np.complex64)
    rows = cli.native_rows(NX, NX_OS)
    for band in range(2):
        maps = np.stack([np.exp(-((x - rng.uniform()) ** 2 + (y - rng.uniform()) ** 2) / .15)
                         * np.exp(2j * np.pi * rng.uniform()) for _ in range(NCOIL)])
        sens[band, :, rows] = maps / np.sqrt(np.sum(abs(maps) ** 2, axis=0))
    phase = np.ones((2, NY), np.complex64)
    phase[1] = np.exp(1j * np.pi * np.arange(NY))
    mask = np.zeros(NY, np.float32)
    mask[::2] = 1
    radius = ((x - .5) / .32) ** 2 + ((y - .5) / .36) ** 2
    water = (radius < .7) * (1 + .3 * np.cos(9 * x))
    ring = (radius >= .7) & (radius < 1)
    region = np.stack([ring, ring], axis=-1)
    truth = np.zeros((2, NX_OS, NY), np.complex64)
    truth[:, rows] = (water + 2.5 * ring)[None] * np.exp(1j * np.array([.3, 1.1]))[:, None, None]
    psf = torch.as_tensor(cli.wave_psf(np.array([0, 1]), meta, cal_encoding, psf_fit, NY))
    terms = {"sens": torch.as_tensor(sens), "phase": torch.as_tensor(phase), "psf": psf,
             "mask": torch.as_tensor(mask[None, None]), "raw_sli": 0, "physical": np.array([0, 1]),
             "lines": np.flatnonzero(mask), "fat": None}
    fat = cli.water_fat_term(np.array([0, 1]), TRUE_FAT_OFFSET_M, region, psf, meta, cal_encoding, psf_fit)
    clean = mb2_wave_forward(torch.as_tensor(truth), terms["sens"], terms["phase"], psf, terms["mask"], fat=fat)
    noise_values = noise * (rng.standard_normal(clean.shape) + 1j * rng.standard_normal(clean.shape))
    terms["data"] = (clean + torch.as_tensor(noise_values.astype(np.complex64))) * terms["mask"]
    return terms, region, truth


def relative(a, b):
    """Return ||a - b|| / ||b|| of two tensors."""
    return float(torch.linalg.vector_norm(a - b) / torch.linalg.vector_norm(b))


class OperatorTests(unittest.TestCase):
    """The two-PSF operator: adjointness, exact single-PSF limits and the partition form."""

    def test_adjoint(self):
        """<E x, y> = <x, E^H y> for the two-PSF operator."""
        terms, region, _ = toy_group()
        meta, cal_encoding, psf_fit = toy_scan()
        fat = cli.water_fat_term(terms["physical"], 1.5e-3, region, terms["psf"], meta, cal_encoding, psf_fit)
        generator = torch.Generator().manual_seed(1)
        x = torch.randn((2, NX_OS, NY), dtype=torch.complex64, generator=generator)
        y = torch.randn((NCOIL, NX_OS, NY), dtype=torch.complex64, generator=generator)
        ax = mb2_wave_forward(x, terms["sens"], terms["phase"], terms["psf"], terms["mask"], fat=fat)
        ahy = mb2_wave_adjoint(y, terms["sens"], terms["phase"], terms["psf"], terms["mask"], fat=fat)
        lhs = (ax.conj().to(torch.complex128) * y).sum()
        rhs = (x.conj().to(torch.complex128) * ahy).sum()
        self.assertLess(float(abs(lhs - rhs) / abs(lhs)), 1e-6)

    def test_partition_form(self):
        """E(P) x + E(P_fat - P)(M x) equals E(P)((1 - M) x) + E(P_fat)(M x)."""
        terms, region, truth = toy_group()
        meta, cal_encoding, psf_fit = toy_scan()
        fat = cli.water_fat_term(terms["physical"], 1.5e-3, region, terms["psf"], meta, cal_encoding, psf_fit)
        x = torch.as_tensor(truth)
        sens, phase, psf, mask = (terms[key] for key in ("sens", "phase", "psf", "mask"))
        expected = (mb2_wave_forward((1 - fat.region) * x, sens, phase, psf, mask)
                    + mb2_wave_forward(fat.region * x, sens, phase, psf + fat.psf_difference, mask))
        self.assertLess(relative(mb2_wave_forward(x, sens, phase, psf, mask, fat=fat), expected), 1e-6)

    def test_empty_region_or_equal_psfs_reproduce_one_psf_exactly(self):
        """M_fat = 0, or P_fat = P_water, gives the single-PSF operator and PCG solution bit for bit."""
        terms, region, truth = toy_group()
        meta, cal_encoding, psf_fit = toy_scan()
        sens, phase, psf, mask, data = (terms[key] for key in ("sens", "phase", "psf", "mask", "data"))
        reference, reference_info = cg_sense_mb2_wave_2d(data, sens, phase, psf, mask, n_iter=300, tol=1e-6,
                                                         verbose=False, return_info=True)
        no_region = cli.water_fat_term(terms["physical"], 1.5e-3, np.zeros_like(region), psf, meta, cal_encoding,
                                       psf_fit)
        zero_offset = cli.water_fat_term(terms["physical"], 0.0, region, psf, meta, cal_encoding, psf_fit)
        self.assertFalse(torch.any(zero_offset.psf_difference != 0))
        x = torch.as_tensor(truth)
        for fat in (no_region, zero_offset):
            self.assertTrue(torch.equal(mb2_wave_forward(x, sens, phase, psf, mask, fat=fat),
                                        mb2_wave_forward(x, sens, phase, psf, mask)))
            self.assertTrue(torch.equal(mb2_wave_adjoint(data, sens, phase, psf, mask, fat=fat),
                                        mb2_wave_adjoint(data, sens, phase, psf, mask)))
            solution, info = cg_sense_mb2_wave_2d(data, sens, phase, psf, mask, n_iter=300, tol=1e-6, verbose=False,
                                                  return_info=True, fat=fat)
            self.assertTrue(torch.equal(solution, reference))
            self.assertEqual(info, reference_info)

    def test_two_species_phantom_is_recovered(self):
        """At the true offset the two-PSF model recovers water and fat; one PSF leaves fat replicas."""
        terms, region, truth = toy_group()
        meta, cal_encoding, psf_fit = toy_scan()
        sens, phase, psf, mask, data = (terms[key] for key in ("sens", "phase", "psf", "mask", "data"))
        truth = torch.as_tensor(truth)
        errors, residuals = {}, {}
        for offset_mm in (0.0, 1.0, 2.0, 3.0):
            fat = cli.water_fat_term(terms["physical"], offset_mm * 1e-3, region, psf, meta, cal_encoding, psf_fit)
            x = cg_sense_mb2_wave_2d(data, sens, phase, psf, mask, n_iter=500, tol=1e-8, verbose=False, fat=fat)
            errors[offset_mm] = relative(x, truth)
            residuals[offset_mm] = relative(mb2_wave_forward(x, sens, phase, psf, mask, fat=fat), data)
        self.assertLess(errors[2.0], .01)
        self.assertGreater(errors[0.0], 10 * errors[2.0])
        self.assertEqual(min(residuals, key=residuals.get), 2.0)
        # Outside the object the one-PSF solution holds replicas, the two-PSF solution does not.
        outside = torch.zeros((2, NX_OS, NY), dtype=torch.bool)
        outside[:, cli.native_rows(NX, NX_OS)] = torch.as_tensor(truth[:, cli.native_rows(NX, NX_OS)] == 0)
        one = cg_sense_mb2_wave_2d(data, sens, phase, psf, mask, n_iter=500, tol=1e-8, verbose=False)
        fat = cli.water_fat_term(terms["physical"], TRUE_FAT_OFFSET_M, region, psf, meta, cal_encoding, psf_fit)
        two = cg_sense_mb2_wave_2d(data, sens, phase, psf, mask, n_iter=500, tol=1e-8, verbose=False, fat=fat)
        self.assertGreater(float(abs(one[outside]).mean()), 10 * float(abs(two[outside]).mean()))


class PredictionTests(unittest.TestCase):
    """Fat frequency, slice-gradient extraction, displacement sign and the selection grid."""

    def test_fat_frequency(self):
        """-3.5 ppm of the 2.89 T Larmor frequency is about -431 Hz."""
        self.assertAlmostEqual(fat_frequency_hz(123232874.0), -431.315, places=2)

    def test_gradient_at_trap_and_arbitrary(self):
        """Trapezoid ramps and arbitrary waveforms are evaluated at block times."""
        system = pp.Opts()
        trap = pp.make_trapezoid("z", system=system, amplitude=-1000.0, rise_time=1e-4, flat_time=1e-3,
                                 fall_time=1e-4, delay=2e-5)
        self.assertEqual(gradient_at(trap, 0.0), 0.0)
        self.assertAlmostEqual(gradient_at(trap, 2e-5 + 5e-5), -500.0)
        self.assertEqual(gradient_at(trap, 2e-5 + 6e-4), -1000.0)
        self.assertEqual(gradient_at(None, 1.0), 0.0)
        arbitrary = pp.make_arbitrary_grad("z", np.linspace(0, -2000, 101), system=system, first=0, last=-2000)
        middle = gradient_at(arbitrary, float(arbitrary.tt[50]))
        self.assertAlmostEqual(middle, -1000.0, places=3)

    def test_negative_gradients_give_a_positive_psf_offset(self):
        """Fat below water on a negative slice gradient moves +|f/G| in the PSF coordinate (minus the slice)."""
        system = pp.Opts(rf_ringdown_time=30e-6, rf_dead_time=100e-6)
        seq = pp.Sequence(system)
        for _ in range(3):
            rf, gz, _ = pp.make_sinc_pulse(np.pi / 2, duration=2e-3, slice_thickness=3e-3, system=system,
                                           delay=system.rf_dead_time, use="excitation", return_gz=True)
            gz = pp.scale_grad(gz, -1)
            seq.add_block(rf, gz)
            for _ in range(2):
                ref, gz_ref, _ = pp.make_sinc_pulse(np.pi, duration=3e-3, slice_thickness=3e-3, system=system,
                                                    delay=system.rf_dead_time, use="refocusing", return_gz=True)
                seq.add_block(ref, pp.scale_grad(gz_ref, -1))
        gradients = slice_select_gradients(seq, excitations=2)
        self.assertEqual(len(gradients["excitation"]), 2)
        self.assertEqual(len(gradients["refocusing"]), 4)
        self.assertTrue(all(g < 0 for values in gradients.values() for g in values))
        predicted = predicted_fat_offsets_m(gradients, fat_frequency_hz(123232874.0))
        low, high = predicted["interval"]
        self.assertGreater(low, 0)
        # Displacement = fat frequency / gradient = slice thickness x |f_fat| / RF bandwidth.
        expected_excitation = 3e-3 * 431.315 / (4 / 2e-3)
        self.assertAlmostEqual(predicted["excitation"][0], expected_excitation, places=6)
        self.assertGreater(high, low)

    def test_grid_covers_the_prediction_with_a_margin(self):
        """The grid holds the step multiples around the predicted interval plus one step each side."""
        grid = offset_grid_m([1.465e-3, 2.562e-3], .25e-3, 1)
        np.testing.assert_allclose(grid * 1e3, np.arange(1.0, 3.0001, .25))
        np.testing.assert_allclose(offset_grid_m([-1e-3, -.4e-3], .25e-3, 0) * 1e3, [-1, -.75, -.5, -.25])
        with self.assertRaisesRegex(ValueError, "implausibly"):
            offset_grid_m([0, .1], .25e-3)
        with self.assertRaisesRegex(ValueError, "positive"):
            offset_grid_m([0, 1e-3], 0)

    def test_selection(self):
        """The lowest total residual wins; vertex, per-group optima and the edge flag are reported."""
        grid = np.array([1.0, 1.25, 1.5, 1.75, 2.0]) * 1e-3
        energy = np.array([[(g - 1.45e-3) ** 2 * 1e6 + 1 for g in grid], [(g - 1.6e-3) ** 2 * 1e6 + 2 for g in grid]])
        result = select_offset(grid, energy, np.array([10.0, 20.0]))
        self.assertEqual(result["chosen_m"], 1.5e-3)
        self.assertAlmostEqual(result["vertex_m"], 1.525e-3, places=9)
        np.testing.assert_allclose(result["per_group_optimum_m"]["values"], [1.45e-3, 1.6e-3], atol=1e-9)
        self.assertFalse(result["at_grid_edge"])
        self.assertEqual(min(result["increase_over_chosen"]), 0)
        edge = select_offset(grid, np.array([[5, 4, 3, 2, 1.], [5, 4, 3, 2, 1.]]), np.array([1.0, 1.0]))
        self.assertTrue(edge["at_grid_edge"])
        self.assertIsNone(local_vertex(grid, [5, 4, 3, 2, 1]))


class MaskTests(unittest.TestCase):
    """Fat region from head and brain masks, the whole-head mask and the NIfTI round trip."""

    def test_region_is_head_minus_dilated_brain(self):
        """Voxels within the margin of the brain stay water; slices without brain are all fat region."""
        head = np.zeros((40, 40, 3), bool)
        head[5:35, 5:35] = True
        brain = np.zeros_like(head)
        brain[12:28, 12:28, :2] = True
        region, no_brain = fat_region_from_masks(head, brain, (.5, .5, 3.0), margin_mm=1.0)
        self.assertEqual(no_brain, [2])
        np.testing.assert_array_equal(region[:, :, 2], head[:, :, 2])
        self.assertFalse(region[11, 20, 0] or region[10, 20, 0])   # 0.5 and 1.0 mm from the brain
        self.assertTrue(region[9, 20, 0] and region[5, 20, 0])     # 1.5 mm and more
        self.assertFalse(region[20, 20, 0])
        with self.assertRaisesRegex(ValueError, "differ in shape"):
            fat_region_from_masks(head, brain[:, :, :2], (.5, .5, 3.0))

    def test_head_mask_fills_the_head_and_drops_thin_ghosts(self):
        """A noisy ring-shaped head is filled; a thin replica line outside it is removed."""
        rng = np.random.default_rng(3)
        x, y = np.mgrid[:120, :120] - 60
        radius = np.hypot(x / 45, y / 50)
        image = np.where(radius < 1, np.where(radius > .8, 3.0, 1.0), 0.0)[:, :, None].repeat(4, axis=2)
        image[10, 20:100, :] = .8        # one-voxel replica line outside the head
        image = image + .02 * rng.standard_normal(image.shape)
        mask, record = head_mask(abs(image), (1.0, 1.0, 3.0))
        truth = radius < 1
        inner, outer = ndimage.binary_erosion(truth), ndimage.binary_dilation(truth, iterations=3)
        for k in range(4):
            self.assertTrue(np.all(mask[:, :, k][inner]) and not np.any(mask[:, :, k][~outer]))
        self.assertFalse(mask[10, 40:80].any())
        self.assertEqual(record["voxels"], int(mask.sum()))

    def test_nifti_round_trip_flips_like_the_export(self):
        """A mask written on the export grid comes back in the reconstruction orientation; other grids fail."""
        mask = np.zeros((6, 5, 4), bool)
        mask[1, 2, 3] = mask[4, 0, 0] = True
        affine = np.diag([.5, .5, 3.0, 1.0])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "mask.nii.gz"
            cli.save_mask_nifti(mask, affine, path)
            saved = np.asarray(nib.load(path).dataobj)
            self.assertEqual(saved[1, 5 - 1 - 2, 4 - 1 - 3], 1)
            np.testing.assert_array_equal(cli.load_mask_nifti(path, affine, mask.shape), mask)
            with self.assertRaises(FileExistsError):
                cli.save_mask_nifti(mask, affine, path)
            with self.assertRaisesRegex(ValueError, "not on the export grid"):
                cli.load_mask_nifti(path, np.diag([.5, .5, 2.0, 1.0]), mask.shape)
            with self.assertRaisesRegex(ValueError, "shape"):
                cli.load_mask_nifti(path, affine, (6, 5, 3))


class CommandLineTests(unittest.TestCase):
    """Options, guards, tags and the PSF slice offset."""

    base = ["prog", "--tse-twix", "t.dat", "--tse-seq", "t.seq", "--output-dir", "out"]

    def parse(self, *extra):
        """Parse the base command line plus ``extra``."""
        with mock.patch("sys.argv", self.base + list(extra)):
            return cli.parse_arguments()

    def test_options(self):
        """Off by default; auto and numbers are accepted; dependent options need the region."""
        args = self.parse()
        self.assertIsNone(args.fat_psf_region)
        self.assertIsNone(args.fat_psf_offset_mm)
        self.assertIsNone(self.parse("--fat-psf-region", "head", "--fat-psf-offset-mm", "auto").fat_psf_offset_mm)
        self.assertEqual(self.parse("--fat-psf-region", "m.nii.gz", "--fat-psf-offset-mm", "1.5").fat_psf_offset_mm,
                         1.5)
        for extra in (["--fat-psf-offset-mm", "1"], ["--fat-psf-brain-mask", "b.nii.gz"],
                      ["--fat-psf-region", "m.nii.gz", "--fat-psf-head-mask", "h.nii.gz"],
                      ["--fat-psf-region", "head", "--fat-psf-offset-mm", "x"],
                      ["--fat-psf-region", "head", "--fat-psf-offset-mm", "nan"]):
            with mock.patch("sys.stderr", new=open(os.devnull, "w")), self.assertRaises(SystemExit):
                self.parse(*extra)

    def test_guard_and_tags(self):
        """Only scans with the z-cosine Wave are accepted; tags name the offset mode."""
        cli.check_water_fat_support({"wave": True, "wave_y": True, "wave_z": True})
        for audit in ({"wave": False, "wave_y": False, "wave_z": False}, {"wave": True, "wave_y": True,
                                                                             "wave_z": False}):
            with self.assertRaisesRegex(ValueError, "z-cosine"):
                cli.check_water_fat_support(audit)
        self.assertEqual(cli.water_fat_suffix(None), "_waterfat")
        self.assertEqual(cli.water_fat_suffix(1.5), "_waterfat1p5mm")
        self.assertEqual(cli.water_fat_suffix(-.5), "_waterfatm0p5mm")

    def test_psf_offset_moves_the_slice_coordinate(self):
        """A PSF offset d equals the PSF of slices at sidecar positions minus d; d = 0 is the same array."""
        meta, cal_encoding, psf_fit = toy_scan()
        psf = cli.wave_psf(np.array([0, 1]), meta, cal_encoding, psf_fit, NY)
        self.assertTrue(np.array_equal(cli.wave_psf(np.array([0, 1]), meta, cal_encoding, psf_fit, NY,
                                                    z_offset_m=0.0), psf))
        moved = dict(meta, slicePositions=meta["slicePositions"] - 1.5e-3)
        np.testing.assert_allclose(cli.wave_psf(np.array([0, 1]), meta, cal_encoding, psf_fit, NY, z_offset_m=1.5e-3),
                                   cli.wave_psf(np.array([0, 1]), moved, cal_encoding, psf_fit, NY), atol=1e-6)
        with self.assertRaisesRegex(ValueError, "z-cosine"):
            cli.wave_psf(np.array([0]), meta, cal_encoding, psf_fit, NY, use_z=False, z_offset_m=1e-3)


class EndToEndTests(unittest.TestCase):
    """The water/fat stage on a toy group: selection, tagged products, resume and settings conflicts."""

    def test_reconstruct_water_fat(self):
        """Auto selects the true offset; products are tagged; the calibrated products are untouched."""
        terms, region, truth = toy_group(noise=2e-3)
        meta, cal_encoding, psf_fit = toy_scan()
        encoding = {"pairs": np.array([[0, 1]]), "mask": terms["mask"][0, 0].numpy()[None]}
        audit = {"MB": 2, "wave": True, "wave_y": True, "wave_z": True, "voxel_mm": [1., 1., 3.],
                 "frequency_hz": 123232874.0, "center_sct_mm": [0., 0., 0.]}
        fat_hz = fat_frequency_hz(audit["frequency_hz"])
        gradients = {"excitation": [fat_hz / 1.6e-3], "refocusing": [fat_hz / 2.4e-3]}
        calls = []

        def loader(scan, group, meta_, basis, calibration_folders, encoding_, cal_encoding_, psf_fit_, audit_,
                   device, crop=0.0, water_fat=None):
            """Stand in for group_terms: the toy group, with its fat term in the water/fat mode."""
            calls.append(water_fat is not None)
            fat = None
            if water_fat is not None:
                fat = cli.water_fat_term(terms["physical"], water_fat["offset_m"], water_fat["region"],
                                         terms["psf"], meta, cal_encoding, psf_fit)
            return dict(terms, fat=fat)

        with tempfile.TemporaryDirectory() as tmp:
            calibration_folders = cli.output_folders(Path(tmp) / "calibration")
            folders = cli.output_folders(Path(tmp) / "tse")
            cli.save_npy(calibration_folders["cache"] / "global_coil_basis.npy", np.eye(NCOIL, dtype=np.complex64))
            mask_path = Path(tmp) / "fat_region.nii.gz"
            cli.save_mask_nifti(region, np.eye(4), mask_path)
            args = argparse.Namespace(device="cpu", max_iterations=500, tolerance=1e-7, min_free_gib=0,
                                      espirit_crop=0.0, fat_psf_region=str(mask_path), fat_psf_offset_mm=None,
                                      fat_psf_head_mask=None, fat_psf_brain_mask=None, synthstrip="mri_synthstrip")
            patches = (mock.patch.object(cli, "group_terms", side_effect=loader),
                       mock.patch.object(cli, "nifti_affine", return_value=(np.eye(4), (1., 1., 3.))),
                       mock.patch.object(cli, "slice_select_gradients", return_value=gradients),
                       mock.patch.object(cli, "sequence_details", return_value=(None,)),
                       mock.patch.object(cli, "save_montage"), mock.patch.object(cli.LOGGER, "disabled", True))
            for patch in patches:
                patch.start()
            try:
                baseline, _ = cli.reconstruct_groups(None, meta, None, calibration_folders, folders, encoding,
                                                     cal_encoding, psf_fit, audit, args)
                cli.export_volume(baseline, None, audit, folders, "lambda0")
                before = {p.name: cli.digest(p) for p in folders["arrays"].iterdir()}
                water_fat, image = cli.reconstruct_water_fat({"seq": None}, None, meta, None, calibration_folders,
                                                             folders, encoding, cal_encoding, psf_fit, audit, args,
                                                             baseline)
                selection = json.loads((folders["reports"] / "lambda0_waterfat_offset_selection.json").read_text())
                self.assertEqual(selection["chosen_offset_mm"], 2.0)
                self.assertEqual(selection["grid_mm"], [1.25, 1.5, 1.75, 2., 2.25, 2.5, 2.75])
                self.assertLess(min(selection["total_relative_residual"]),
                                selection["calibrated_psf_total_relative_residual"])
                self.assertAlmostEqual(water_fat["offset_m"], TRUE_FAT_OFFSET_M)
                rows = cli.native_rows(NX, NX_OS)
                recovered = image[:, :, [0, 1]].transpose(2, 0, 1)
                error = np.linalg.norm(recovered - truth[:, rows]) / np.linalg.norm(truth[:, rows])
                calibrated_error = (np.linalg.norm(baseline.transpose(2, 0, 1) - truth[:, rows])
                                    / np.linalg.norm(truth[:, rows]))
                self.assertLess(error, calibrated_error / 5)
                for name in ("arrays/lambda0_waterfat_group_00.npy", "arrays/lambda0_waterfat_complex_physical_slices.npy",
                             "nifti/lambda0_waterfat_magnitude.nii.gz", "nifti/lambda0_waterfat_fat_region.nii.gz",
                             "reports/lambda0_waterfat_settings.json", "reports/lambda0_waterfat_completed.json",
                             "reports/lambda0_waterfat_fat_region.json", "reports/operator_tests_waterfat.json",
                             "reports/lambda0_waterfat_offset_sweep_group_00.json"):
                    self.assertTrue((Path(tmp) / "tse" / name).exists(), name)
                self.assertEqual({p.name: cli.digest(p) for p in folders["arrays"].iterdir() if p.name in before},
                                 before)
                report = json.loads((folders["reports"] / "lambda0_waterfat_group_00.json").read_text())
                self.assertEqual(report["water_fat"]["fat_offset_mm"], 2.0)
                # A rerun resumes from the saved files without solving again.
                calls.clear()
                again, image_again = cli.reconstruct_water_fat({"seq": None}, None, meta, None, calibration_folders,
                                                               folders, encoding, cal_encoding, psf_fit, audit, args,
                                                               baseline)
                self.assertEqual(calls, [])
                np.testing.assert_array_equal(image_again, image)
                # A fixed offset gets its own tag; another region under the same tag is rejected.
                fixed = argparse.Namespace(**dict(vars(args), fat_psf_offset_mm=2.0))
                _, image_fixed = cli.reconstruct_water_fat({"seq": None}, None, meta, None, calibration_folders,
                                                           folders, encoding, cal_encoding, psf_fit, audit, fixed,
                                                           baseline)
                np.testing.assert_array_equal(image_fixed, image)
                self.assertTrue((folders["arrays"] / "lambda0_waterfat2mm_group_00.npy").exists())
                other = Path(tmp) / "other_region.nii.gz"
                cli.save_mask_nifti(~region, np.eye(4), other)
                with self.assertRaisesRegex(ValueError, "Existing provenance differs"):
                    cli.reconstruct_water_fat({"seq": None}, None, meta, None, calibration_folders, folders,
                                              encoding, cal_encoding, psf_fit, audit,
                                              argparse.Namespace(**dict(vars(args), fat_psf_region=str(other))),
                                              baseline)
            finally:
                for patch in patches:
                    patch.stop()


if __name__ == "__main__":
    unittest.main()
