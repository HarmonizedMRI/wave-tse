# Troubleshooting

## Sequence generation

**`ESP ... is below the 14.89 ms floor`.** `TE1Requested` is shorter than the
shared echo-spacing floor of the TSE generators; see
[Echo spacing](sequence.md#echo-spacing).

**`... was not included in the RF echo-train simulation` (warning).** Any
echo spacing other than 15.2857 ms passes the sequence timing checks only.

**A system check stops generation.** With `execute_system_check_code` true,
the gradient model of the selected `sys_type` must be the saved
`system_asc_file` or lie in its folder, and `safe_pns_prediction_path` must
point to the `external/safe_pns_prediction` submodule. Run
`git submodule update --init external/safe_pns_prediction` after cloning.

**`system_asc_file ... does not match sys_type=...`.** The saved `.asc` file
is the model of another scanner, and the model of the system selected at the
prompt is not in the same folder. Select the system the saved file belongs
to, or copy the expected `.asc` file into that folder (or choose it in the
path settings).

**The calibration refuses to write.** It never overwrites an export; choose a
new `out_path`.

**A k-space viewer shows kz off the ky axis at the MB2 ADCs.** This is the
CAIPI blip, not unbalanced slice gradients: kz alternates between 0 and
-6.67 1/m at the default FOV/2 shift and is rewound after every readout. The
generator checks the residual itself; see the note below the MB2 parameter
table in [Sequence generation](sequence.md#seqtse_2d_wave_mb2v_v3m). The
ADCs after the TSE belong to the appended calibration: the ky and kz
projection lines and the 32 x 32 ky-kz ACS grid.

**`The calibration y-sine (or z-cosine) Wave differs from the TSE Wave`.**
The appended calibration designs its Wave like the TSE and refuses to write
when the two differ. Report it with the generator parameters; do not edit
the Wave functions of only one of them.

**`compare_sequence_exports.py` reports differences.** Only `OutputPath`, the
signature hash and the sidecar path fields may differ. Check that the
generator parameters match the reference export (see the reproduction table
in [Sequence generation](sequence.md#reproducing-the-reference-exports)) and
that the same Pulseq version was used; formatting-only differences are marked
as numerically equal.

## Reconstruction

**`The TSE sidecar has no appended calibration; pass --calibration-twix/--calibration-seq`.**
The TSE was exported with `isAppendCalibration = false` (or before the
appended calibration existed). Reconstruct it with the separate mixed
calibration of the same session.

**`The TSE TWIX file has no refscan stream` or `refscan LIN coverage differs`.**
The TWIX file holds no or not all calibration readouts, for example when the
scan was stopped before the calibration. Check that the measurement ran to
the end.

**`The ACS planes do not have the z orientation of the z projection`.** The
coil maps of the 3D ACS and the no-Wave z projection disagree; see
`reports/calibration_acs_vs_z_projection.json` in the calibration folder. A
reversed winner means a z-convention error and must be investigated before
any reconstruction; a low correlation in both orientations points to motion
or too little signal. Do not reconstruct with these maps.

**`Existing provenance differs: .../input_manifest.json`.** The folder holds
results of other inputs or settings. Use a new `--output-dir` (or a new
`--calibration-dir` when the calibration inputs, `--virtual-coils` or the
ESPIRiT settings changed). Wave PSF settings do not require a new calibration
folder; their results are tagged.

**`Recorded sequence ... differs`.** The TWIX header names another `.seq`
file. Pass the exact sequence exported for that acquisition.

**`Only transverse or transverse-dominant oblique prescriptions are
supported`.** The slice-direction and NIfTI conventions hold while the slice
normal is dominated by +Tra, including tilted stacks (T>C, T>S).

**`Raw ADC chronology is not the sequence order ...`.** The TWIX file and the
sequence do not belong together, or the file ended early. When a scan was
stopped after its last useful readouts, `--allow-missing-final-adcs N` accepts
up to `N` missing final ADCs, provided the acquired ADCs are an exact prefix of
the sequence order.

**`RF/Gz physical mapping error` or `RF waveform slice translation not
verified`.** The excitation frequencies or RF waveforms do not place the slice
groups at the sidecar positions. Check that the sidecar belongs to the
sequence and that the scan used the same calibration geometry.

**`Scanner MDH slice offsets differ ... for both signs`.** The scanner slice
positions do not follow the slice positions listed for the mapped groups.
The raw SLI counters, sequence labels and sidecar are inconsistent; do not
reconstruct.

**`TSE and calibration trajectories do not match`.** The readout, PE or Wave
encoding of the TSE differs from the calibration, for example a calibration
exported with other Wave cycles or amplitude.

**`Calibration does not establish the negative Fourier-z convention`.** The
calibration's direct slices and Fourier-z projection do not agree; the
calibration acquisition cannot be used. The decision uses only slices whose
Fourier-z coil profile differs from its mirror (mirror correlation <= 0.9):
all of them must favor the negative convention, with a median normalized gap
(neg - pos) / (1 - mirror) of at least 0.5. A coil that varies slowly along z
(the 18-channel HeadNeck_20 of 2026-11-09) keeps the positive score high
without contradicting the negative convention.

**`Calibration Fourier-z direction is inconclusive`.** Fewer than 10 supported
slices have a Fourier-z coil profile that differs from its mirror, so the
direction cannot be decided; use a longer object or a coil with more z
structure.

**`Wave PSF validation failed`.** Inspect
`figures/wave_coefficient_fit_<tag>.png` and
`reports/wave_coefficient_fit_<tag>.json` in the calibration folder. If the
automatic interval rejects a calibration whose central readout is clean,
rerun with a reviewed central interval `--psf-fit-range START STOP` read off
that figure (the research pipeline used `1120 1520` for the 2640-sample
readout of the TerraX 0.25 mm scan); the held-out samples outside the interval
must still pass. A setting that failed once fails again immediately; choose
another setting.

**`MB1/FLASH physical mapping not established`.** The MB1 slices match the
slice-reversed FLASH maps at least as well as the stated ones, or do not
match the stated ones clearly; see `reports/mb1_flash_mapping_validation.json`.
A stated residual above the reversed one on any slice whose reversed candidate
is not adjacent (`reversed_candidate_adjacent: false`) means that the slice
mapping or the calibration geometry is wrong; do not reconstruct. The centre
test slice, whose reversed candidate is its neighbour, does not decide. A deciding
slice with `established_by: null` missed the residual limits and either holds
too little signal, or its noise is too low to explain the residual
(`noise_only_residual` below the limits), which points to a poor fit rather
than to noise: check the Wave PSF and the calibration. The noise estimate
needs readout margins outside the native FOV (readout oversampling of at
least 1.67). A report that failed is kept; to evaluate the same folder again,
for example after a software update, move that report aside.

**`MB2 operator tests failed` or `Group ... failed its finite/convergence
gate`.** The failed report is saved with a time stamp in `reports/`. Increase
`--max-iterations` only if CG converges slowly but steadily; nonfinite values
point to invalid sensitivities or data.

**`Partial checkpoint of group ...`.** A previous run stopped between writing
a group array and its report. Move the incomplete pair aside or use a new
output folder.

**`CSM diagnostics without maps for physical slices ...`.** An ESPIRiT run
stopped between the diagnostics and the map of these slices. Move the listed
`arrays/csm_diagnostics_XX.npz` files aside and rerun.

**ESPIRiT takes hours on the CPU.** SigPy's CPU ESPIRiT uses one thread; use
`--csm-workers N` (N parallel processes) or `--csm-device 0`.

**GPU options.** `--device cuda` needs a CUDA-enabled PyTorch;
`--csm-device 0` needs CuPy for SigPy. Without them, run on the CPU.

**Noisy bands or blotches in the background of an accelerated scan.** With
the default crop-0 maps every pixel of the FOV is an unknown, and the
lambda-0 solution shows the amplified noise of the empty FOV in the g-factor
pattern (bands spaced FOV/R along the accelerated axis). Reconstruct the same
scan again into the same folder with `--espirit-crop 0.8`; the results are
written as `lambda0_crop0p8_*` next to the crop-0 ones. See
[ESPIRiT crop](reconstruction.md#espirit-crop-optional) for when a crop
removes real signal.

**`No ESPIRiT eigenvalues for the crop of physical slice ...`.** The
calibration folder holds maps without their `arrays/csm_diagnostics_XX.npz`
eigenvalue maps, which `--espirit-crop` needs. Reconstruct with a new
`--calibration-dir`.

### Water/fat two-PSF mode

**A faint halo just outside the scalp, about one Wave period (Ncycles
pixels) from it along the readout, in an MB2 Wave scan.** These are replicas
of subcutaneous fat, displaced along the slice by its chemical shift; the
z-Wave PSF of the nominal slice does not fit it. Reconstruct again into the
same folder with `--fat-psf-region head`; see
[Water/fat two-PSF mode](reconstruction.md#waterfat-two-psf-mode-optional-z-wave).

**`--fat-psf-region needs a Wave scan with the z-cosine Wave`.** The y-sine
MB1 Wave and Cartesian data do not depend on the slice position; omit the
option.

**`SynthStrip (...) was not found` or `SynthStrip failed`.** Set up the
FreeSurfer environment (`FREESURFER_HOME` and its setup script) before the
command, or pass `--synthstrip /path/to/mri_synthstrip`. FreeSurfer 8.1.0's
SynthStrip fails on large volumes ("quantile() input tensor is too large");
use 7.5.0, or give a brain mask with `--fat-psf-brain-mask`.

**`Mask ... is not on the export grid`.** Region, head and brain masks must
have the shape and affine of this reconstruction's
`nifti/lambda0_magnitude.nii.gz`; resample them onto that grid first.

**`The fat offset with the lowest residual ... lies at the edge of the
predicted grid` (warning).** The data prefer an offset outside the
displacements predicted from the slice-select gradients. Check
`reports/<tag>_offset_selection.json`; a fixed `--fat-psf-offset-mm` writes
its own tag.

**`Existing provenance differs: .../<tag>_settings.json`.** The folder holds
water/fat results of another fat region or offset rule under the same tag.
A fixed offset writes its own tag; for another region, move the `<tag>_*`
files aside or use a new output folder.

### L1-wavelet regularization

**`L1-wavelet regularization is implemented for MB2 scans only`.** MB1 data
are reconstructed exactly from a complete grid; omit
`--l1-threshold-multiple`.

**`The native ... matrix does not allow ... periodized wavelet levels`.**
Both native matrix sizes must be divisible by `2**levels`; the default
440 x 440 matrix allows 3, a 440 x 220 export needs `--l1-wavelet-levels 2`.

**`The lambda-0 prediction holds ...% of the far-margin power`.** The Wave
spread reaches the outer 20% of the oversampled readout, so these margins
cannot measure the noise covariance. L1 needs more readout oversampling or a
smaller Wave spread for this protocol.

**`... too few data per unknown to estimate the noise profile` or `Only ...
sampled PE lines lie in the outer 30% of the grid`.** The lambda-0 residual of
the central group cannot measure the readout noise profile: the fit leaves
less than 20% of the noise somewhere in the FOV (too few sampled lines or
virtual coils per band unknown), or fewer than 8 outer PE lines are sampled.

**`Changed noise profile`, `Partial noise profile`, `Noise-only result of
another profile or group` or `L1 checkpoint of group ... belongs to another
noise profile`.** The folder holds L1 results of another run. Move
`cache/l1_noise_profile.npz`, `reports/l1_noise_profile.json`,
`reports/l1_noise_null_group_XX.json` and the `l1c*` files of `arrays/`,
`reports/`, `nifti/` and `figures/` aside; the lambda-0 results can stay.

**`The synthetic noise solve of the noise profile did not converge` or `The
noise-only solve of group ... did not converge`.** CG on noise data reached
`--max-iterations`. A larger budget changes the input manifest and needs a new
output folder.

**`L1 group ... used the full budget of ... FISTA iterations` (warning).**
The result is kept. If `fista_relative_change_last10` in the group report is
still well above `--l1-tolerance`, rerun with a larger `--l1-max-iterations`,
which writes a new tag.
