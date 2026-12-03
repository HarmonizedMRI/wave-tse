"""Water/fat two-PSF model of Wave-encoded SMS TSE data.

Fat resonates about 3.5 ppm below water. Against the slice-select gradient of
an RF pulse this frequency offset moves the fat that the pulse acts on along
the slice direction, by ``-f_fat / G`` (excitation and refocusing pulses have
different gradients, hence different displacements). The z-Wave PSF changes
with the slice coordinate, so fat reconstructed with the PSF of the nominal
slice leaves replicas one Wave period along the readout. The two-PSF model

``E x = E(P_water) x + E(P_fat - P_water)(M_f x)``

gives the voxels of the fat region ``M_f`` the PSF evaluated at the slice
coordinate moved by the fat displacement; it equals
``E(P_water)((1 - M_f) x) + E(P_fat)(M_f x)`` for a binary region. The
difference form makes ``M_f = 0`` or ``P_fat = P_water`` reproduce the
single-PSF operator exactly. The operator itself lives in
:mod:`utils.mb2_cg_sense_wave` (argument ``fat``); this module holds the
displacement prediction, the offset selection and the region masks.

Coordinates: the reconstruction evaluates the z-Wave PSF at ``z = -s``, with
``s`` the sidecar slice position, which equals the excitation carrier divided
by the slice gradient. A frequency offset ``df`` therefore moves the slice
by ``-df / G`` in ``s`` and by ``+df / G`` in the PSF coordinate.
"""

from dataclasses import dataclass

import numpy as np
from scipy import ndimage

# Main methylene resonance of fat relative to water.
FAT_CHEMICAL_SHIFT_PPM = -3.5


@dataclass(frozen=True)
class FatTerm:
    """Second PSF term of the two-PSF operator of one slice group.

    Attributes:
        psf_difference: torch.Tensor complex64 (band, Nx_os, Ny), the fat
            PSF minus the water PSF.
        region: torch.Tensor float32 (band, Nx_os, Ny), 1 in the fat region
            and 0 elsewhere (zero outside the native readout rows).
    """

    psf_difference: object
    region: object


def fat_frequency_hz(larmor_hz, ppm=FAT_CHEMICAL_SHIFT_PPM):
    """Return the fat frequency offset [Hz] for a water Larmor frequency [Hz]."""
    return float(ppm) * 1e-6 * float(larmor_hz)


def gradient_at(gradient, time_s):
    """Return the amplitude [Hz/m] of a Pulseq gradient event at a block time.

    Args:
        gradient: PyPulseq ``trap`` or arbitrary ``grad`` event, or None.
        time_s: Time from the start of the block [s].

    Returns:
        float: Amplitude at ``time_s``; 0 without an event or outside it.
    """
    if gradient is None:
        return 0.0
    if gradient.type == "trap":
        t = time_s - gradient.delay
        rise, flat, fall = gradient.rise_time, gradient.flat_time, gradient.fall_time
        if t < 0 or t > rise + flat + fall:
            return 0.0
        if t < rise:
            return float(gradient.amplitude * t / rise)
        if t <= rise + flat:
            return float(gradient.amplitude)
        return float(gradient.amplitude * (rise + flat + fall - t) / fall)
    times = np.asarray(gradient.tt, float) + gradient.delay
    return float(np.interp(time_s, times, np.asarray(gradient.waveform, float), left=0.0, right=0.0))


def slice_select_gradients(sequence, excitations=2):
    """Return the slice-axis gradient at the center of every RF pulse of the first echo trains.

    Args:
        sequence: PyPulseq sequence of the TSE.
        excitations: Number of excitation pulses whose echo trains are read;
            the walk stops at the next excitation.

    Returns:
        dict: ``"excitation"`` and ``"refocusing"`` lists of gradient
        amplitudes [Hz/m] on the logical slice (z) axis, one per pulse.

    Raises:
        ValueError: If no excitation, no refocusing pulse or a pulse without
            slice gradient is found.
    """
    found = {"excitation": [], "refocusing": []}
    count = 0
    for block_id in sequence.block_events:
        block = sequence.get_block(block_id)
        rf = block.rf
        if rf is None or rf.use not in found:
            continue
        if rf.use == "excitation":
            count += 1
            if count > excitations:
                break
        value = gradient_at(block.gz, rf.delay + rf.center)
        if value == 0:
            raise ValueError(f"The {rf.use} pulse of block {block_id} has no slice gradient at its center")
        found[rf.use].append(value)
    if not found["excitation"] or not found["refocusing"]:
        raise ValueError("The TSE sequence has no excitation and refocusing pulses with slice gradients")
    return found


def predicted_fat_offsets_m(gradients, fat_hz):
    """Return the fat displacement [m] in the PSF slice coordinate for each pulse type.

    Args:
        gradients: :func:`slice_select_gradients` result [Hz/m].
        fat_hz: Fat frequency offset [Hz] (negative).

    Returns:
        dict: per pulse type the sorted unique displacements ``fat_hz / G``
        (rounded to 1 um) and the overall ``interval`` [min, max].
    """
    offsets = {use: sorted({round(fat_hz / g, 6) for g in values}) for use, values in gradients.items()}
    every = [value for values in offsets.values() for value in values]
    return {**offsets, "interval": [min(every), max(every)]}


def offset_grid_m(interval_m, step_m, margin_steps=1):
    """Return the offset grid of the automatic selection.

    The grid holds the multiples of ``step_m`` that cover ``interval_m`` and
    extend it by ``margin_steps`` steps on each side, so that an optimum at
    a predicted displacement is not a grid edge.

    Args:
        interval_m: [min, max] predicted displacement [m].
        step_m: Grid step [m], positive.
        margin_steps: Extra steps beyond each end.

    Returns:
        numpy.ndarray: Increasing offsets [m].

    Raises:
        ValueError: For a nonpositive step or an interval longer than 100 steps.
    """
    if not step_m > 0:
        raise ValueError("The offset step must be positive")
    low = int(np.floor(interval_m[0] / step_m + 1e-9)) - margin_steps
    high = int(np.ceil(interval_m[1] / step_m - 1e-9)) + margin_steps
    if high - low > 100:
        raise ValueError(f"Predicted fat displacement interval {interval_m} m is implausibly long")
    return np.arange(low, high + 1) * step_m


def parabola_vertex(x, y):
    """Return the vertex of the parabola through three points, or None if it opens downward."""
    a, b, _ = np.polyfit(np.asarray(x, float), np.asarray(y, float), 2)
    return float(-b / (2 * a)) if a > 0 else None


def local_vertex(offsets, values):
    """Return the parabola vertex through the minimum of ``values`` and its two neighbors.

    Args:
        offsets: Increasing grid offsets.
        values: Objective at each offset.

    Returns:
        float or None: Vertex offset; None at a grid edge or for a concave triple.
    """
    index = int(np.argmin(values))
    if index == 0 or index == len(values) - 1:
        return None
    return parabola_vertex(offsets[index - 1:index + 2], values[index - 1:index + 2])


def select_offset(offsets_m, residual_energy, data_energy):
    """Choose the fat offset with the lowest total data residual over all groups.

    Args:
        offsets_m: (offset,) grid [m].
        residual_energy: (group, offset) squared data residual ``||E x - y||^2``
            of the lambda-0 solution of each group at each offset.
        data_energy: (group,) squared norm of the sampled data of each group.

    Returns:
        dict: ``chosen_m`` (grid point of the lowest total), the total relative
        residual ``sqrt(sum_g r_g / sum_g |y_g|^2)`` and its increase over the
        chosen point per offset, the local parabola vertex of the total
        ``vertex_m``, the per-group optima (local vertices, or grid points at
        an edge) and ``at_grid_edge``.
    """
    offsets_m = np.asarray(offsets_m, float)
    residual_energy = np.asarray(residual_energy, float)
    total = np.sqrt(residual_energy.sum(axis=0) / np.sum(data_energy))
    index = int(np.argmin(total))
    per_group = []
    for row in residual_energy:
        vertex = local_vertex(offsets_m, row)
        per_group.append(float(offsets_m[int(np.argmin(row))]) if vertex is None else vertex)
    return {"chosen_m": float(offsets_m[index]), "total_relative_residual": total.tolist(),
            "increase_over_chosen": (total / total[index] - 1).tolist(),
            "vertex_m": local_vertex(offsets_m, total**2),
            "per_group_optimum_m": {"values": per_group, "min": min(per_group), "median": float(np.median(per_group)),
                                    "max": max(per_group)},
            "at_grid_edge": index in (0, len(offsets_m) - 1)}


def disk(radius_mm, voxel_mm):
    """Return an elliptical in-plane structuring element of the given radius [mm]."""
    rx, ry = (max(int(np.floor(radius_mm / v)), 0) for v in voxel_mm[:2])
    x, y = np.mgrid[-rx:rx + 1, -ry:ry + 1]
    return (x * voxel_mm[0])**2 + (y * voxel_mm[1])**2 <= radius_mm**2 + 1e-9


def head_mask(magnitude, voxel_mm, relative_threshold=0.05, smoothing_mm=1.0, opening_mm=3.0,
              closing_mm=1.5, border_mm=5.0, noise_multiple=6.0):
    """Return a whole-head mask of a magnitude volume.

    In-plane Gaussian smoothing; threshold the larger of a fraction of the
    99th percentile and the border noise level (median plus a multiple of
    the robust standard deviation of the in-plane border); per slice an
    opening, which removes thin ghosts and replicas, and a closing; the
    largest 26-connected component; per slice hole filling.

    Args:
        magnitude: (Nx, Ny, slice) magnitude.
        voxel_mm: Voxel size [mm] along (x, y, slice).
        relative_threshold, smoothing_mm, opening_mm, closing_mm, border_mm,
        noise_multiple: Rule parameters (defaults as stated).

    Returns:
        tuple: Boolean (Nx, Ny, slice) mask and a JSON summary of the rule.

    Raises:
        ValueError: If nothing is above the threshold.
    """
    magnitude = np.asarray(magnitude, np.float64)
    smooth = ndimage.gaussian_filter(magnitude, (smoothing_mm / voxel_mm[0], smoothing_mm / voxel_mm[1], 0))
    level = float(np.percentile(smooth, 99))
    bx, by = (max(1, int(round(border_mm / v))) for v in voxel_mm[:2])
    shell = np.ones(magnitude.shape[:2], bool)
    shell[bx:-bx, by:-by] = False
    border = smooth[shell]
    median = float(np.median(border))
    sigma = 1.4826 * float(np.median(abs(border - median)))
    threshold = max(relative_threshold * level, median + noise_multiple * sigma)
    mask = smooth > threshold
    opening, closing = disk(opening_mm, voxel_mm), disk(closing_mm, voxel_mm)
    for k in range(mask.shape[2]):
        mask[:, :, k] = ndimage.binary_closing(ndimage.binary_opening(mask[:, :, k], opening), closing)
    labels, count = ndimage.label(mask, np.ones((3, 3, 3), bool))
    if count == 0:
        raise ValueError("No voxel is above the head-mask threshold")
    sizes = ndimage.sum_labels(mask, labels, np.arange(1, count + 1))
    mask = labels == 1 + int(np.argmax(sizes))
    for k in range(mask.shape[2]):
        mask[:, :, k] = ndimage.binary_fill_holes(mask[:, :, k])
    return mask, {"rule": "in-plane Gaussian smoothing; threshold max(relative x p99, border median + k x robust "
                          "sigma); per-slice opening and closing; largest 26-connected component; per-slice "
                          "hole filling",
                  "relative_threshold": relative_threshold, "smoothing_mm": smoothing_mm, "opening_mm": opening_mm,
                  "closing_mm": closing_mm, "border_mm": border_mm, "noise_multiple": noise_multiple,
                  "p99": level, "border_median": median, "border_robust_sigma": sigma, "threshold": threshold,
                  "voxels": int(mask.sum())}


def fat_region_from_masks(head, brain, voxel_mm, margin_mm=1.0):
    """Return the extracranial fat region: head minus the brain dilated by ``margin_mm``.

    The region holds scalp, subcutaneous fat, skull with its marrow,
    muscles and orbits. Slices without brain voxels (caudal slices) are
    entirely fat region.

    Args:
        head, brain: Boolean (Nx, Ny, slice) masks on the same grid.
        voxel_mm: Voxel size [mm] along (x, y, slice).
        margin_mm: In-plane distance from the brain mask that stays water.

    Returns:
        tuple: Boolean (Nx, Ny, slice) region and the list of slice indices
        without brain voxels.

    Raises:
        ValueError: If the masks differ in shape.
    """
    head, brain = np.asarray(head, bool), np.asarray(brain, bool)
    if head.shape != brain.shape:
        raise ValueError(f"Head mask {head.shape} and brain mask {brain.shape} differ in shape")
    region = np.zeros(head.shape, bool)
    no_brain = []
    for k in range(head.shape[2]):
        if not brain[:, :, k].any():
            region[:, :, k] = head[:, :, k]
            no_brain.append(k)
            continue
        distance = ndimage.distance_transform_edt(~brain[:, :, k], sampling=voxel_mm[:2])
        region[:, :, k] = head[:, :, k] & (distance > margin_mm)
    return region, no_brain
