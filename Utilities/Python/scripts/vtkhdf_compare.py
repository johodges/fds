"""Compares the Smokeview and VTKHDF output of the same FDS model.

Verification/VTK/vtkhdf_compare_smv.fds and vtkhdf_compare_vtk.fds differ
only in CHID and in &DUMP WRITE_FORMAT. Run both with the same number of
MPI processes, then run this script. It reads each format with pyfdstools
and compares the two value by value:

    SLCF   every 2-D and 3-D slice of every mesh: identical values
    BNDF   every obstruction patch of every mesh: identical values
    SM3D   HRRPUV and temperature: identical bytes. Soot is scaled
           differently by the two formats (by the frame maximum in the
           Smokeview file, as an opacity in the VTKHDF file), so the soot
           bytes are decoded and checked for consistency instead
    PART   every particle, matched by tag: identical times, positions and
           quantities
    CSV    the device and HRR files: identical values

Points are matched by their coordinates, and frames by their times, so the
check does not depend on the order in which either format stores them.

Usage, from Utilities/Python:

    python scripts/vtkhdf_compare.py [--smv-dir DIR] [--vtk-dir DIR]
                                     [--out-dir DIR] [--no-plot]

The script prints a summary, writes it to vtkhdf_compare_summary.csv and a
plot of sample histories to vtkhdf_compare.png in the output directory, and
exits with status 1 if any comparison fails. It needs pyfdstools with the
h5py based VTKHDF reader: pip install "pyfdstools[vtkhdf]".
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

import pyfdstools as fds
from pyfdstools import extractVTKHDFdata as vh

SMV_CHID = 'vtkhdf_compare_smv'
VTK_CHID = 'vtkhdf_compare_vtk'

# Coordinates are matched after rounding to this many decimal places (m)
DECIMALS = 4

# Frame times are matched within this tolerance (s)
TIME_TOL = 1.e-5

DEFAULT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           '..', '..', '..', 'Verification', 'VTK')


class Results:
    """Collects one summary row per comparison, and histories to plot."""

    columns = ['Output', 'Item', 'Frames', 'Values', 'Mismatches',
               'Max abs diff', 'Check', 'Result']

    def __init__(self):
        self.rows = []
        self.traces = []

    def add(self, output, item, frames, values, mismatches, max_diff, check,
            result=None):
        if result is None:
            result = 'PASS' if mismatches == 0 else 'FAIL'
        self.rows.append([output, item, frames, values, mismatches, max_diff,
                          check, result])

    def identical(self, output, item, frames, smv, vtk):
        """Adds a row requiring the two arrays to be equal everywhere."""

        smv = np.asarray(smv, dtype=np.float64)
        vtk = np.asarray(vtk, dtype=np.float64)
        if smv.shape != vtk.shape:
            self.add(output, item, frames, smv.size, smv.size, np.nan,
                     'shapes %s and %s differ' % (smv.shape, vtk.shape), 'FAIL')
            return
        differ = (smv != vtk) & ~(np.isnan(smv) & np.isnan(vtk))
        max_diff = float(np.nanmax(np.abs(smv - vtk))) if smv.size > 0 else 0.
        self.add(output, item, frames, smv.size, int(np.count_nonzero(differ)),
                 max_diff, 'identical')

    def missing(self, output, item, reason, result='FAIL'):
        self.add(output, item, '-', 0, 0, np.nan, reason, result)

    def trace(self, title, ylabel, times, smv, vtk):
        self.traces.append((title, ylabel, times, smv, vtk))

    def table(self):
        return pd.DataFrame(self.rows, columns=self.columns)


def coordinate_keys(xyz):
    """Rounds point coordinates into hashable keys."""

    rounded = np.round(np.asarray(xyz, dtype=np.float64), DECIMALS) + 0.
    return [tuple(row) for row in rounded]


def match_points(smv_xyz, vtk_xyz):
    """Returns the index of the VTKHDF point at each Smokeview point.

    Returns None unless the two sets of points are the same.
    """

    smv_keys = coordinate_keys(smv_xyz)
    vtk_keys = coordinate_keys(vtk_xyz)
    if len(smv_keys) != len(vtk_keys):
        return None
    lookup = {key: i for i, key in enumerate(vtk_keys)}
    if len(lookup) != len(vtk_keys):
        return None
    try:
        return np.array([lookup[key] for key in smv_keys], dtype=np.int64)
    except KeyError:
        return None


def match_times(smv_times, vtk_times):
    """Returns the index of the VTKHDF step at each Smokeview frame time.

    Returns None if any Smokeview frame has no VTKHDF step at its time.
    """

    smv_times = np.asarray(smv_times, dtype=np.float64)
    vtk_times = np.asarray(vtk_times, dtype=np.float64)
    if len(vtk_times) == 0:
        return None
    index = np.array([np.argmin(np.abs(vtk_times - t)) for t in smv_times], dtype=np.int64)
    if np.any(np.abs(vtk_times[index] - smv_times) > TIME_TOL):
        return None
    return index


def frames_label(smv_times, vtk_times, extra_vtk=0):
    """Describes the frame counts, and whether they are as expected."""

    ok = len(vtk_times) == len(smv_times) + extra_vtk
    return '%d of %d' % (len(smv_times), len(vtk_times)), ok


def part_slices(part_sizes):
    """Returns the slice of the step's points that each part occupies."""

    ends = np.cumsum(part_sizes)
    starts = ends - np.asarray(part_sizes)
    return [slice(int(s), int(e)) for s, e in zip(starts, ends)]


def node_coordinates(grid, lims):
    """Coordinates of the grid nodes in index range lims, i fastest last."""

    axes = [grid[a][lims[2*a]:lims[2*a+1]+1, 1] for a in range(3)]
    return np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1, 3)


def compare_csv(results, smv_dir, vtk_dir, suffix):
    smv = pd.read_csv(os.path.join(smv_dir, SMV_CHID + suffix), header=1)
    vtk = pd.read_csv(os.path.join(vtk_dir, VTK_CHID + suffix), header=1)
    if list(smv.columns) != list(vtk.columns):
        results.missing('CSV', SMV_CHID + suffix, 'columns differ')
        return
    results.identical('CSV', SMV_CHID + suffix, '%d rows' % (len(smv)),
                      smv.values, vtk.values)


def compare_slices(results, smv_dir, vtk_dir, grids):
    quantities, files, _, meshes, centers, _ = fds.readSLCFquantities(SMV_CHID, smv_dir)
    vtk_files = vh.getVTKHDFFileList(vtk_dir, VTK_CHID)['SLCF']
    vtk_series = [vh.readVTKHDFseries(f) for f in vtk_files]
    traced = False
    for qty, file, mesh, cell_centered in zip(quantities, files, meshes, centers):
        name = os.path.basename(file)
        item = '%s %s' % (name, qty)
        if cell_centered:
            results.missing('SLCF', item, 'cell centered slices are not compared', 'SKIP')
            continue
        lims, data, smv_times = fds.readSingleSlcfFile(file)
        xyz = node_coordinates(grids[int(mesh)-1], lims)
        smv_values = data.reshape(-1, data.shape[-1]).T

        found = None
        for series in vtk_series:
            if qty not in series['data']:
                continue
            for part in part_slices(series['partSizes']):
                index = match_points(xyz, series['points'][part])
                if index is not None:
                    found = (series, part, index)
                    break
            if found is not None:
                break
        if found is None:
            results.missing('SLCF', item, 'no VTKHDF slice has these points')
            continue
        series, part, index = found
        frames, frames_ok = frames_label(smv_times, series['times'])
        steps = match_times(smv_times, series['times'])
        if steps is None or not frames_ok:
            results.missing('SLCF', item, 'frame times differ (%s)' % (frames))
            continue
        vtk_values = series['data'][qty][steps][:, part][:, index]
        results.identical('SLCF', item, frames, smv_values, vtk_values)

        if not traced and qty == 'TEMPERATURE' and lims[2] == lims[3]:
            hottest = int(np.argmax(smv_values.mean(axis=0)))
            x, y, z = xyz[hottest]
            results.trace('Slice %s, node (%.2f, %.2f, %.2f)' % (name, x, y, z),
                          'Temperature (C)', smv_times,
                          smv_values[:, hottest], vtk_values[:, hottest])
            traced = True


def compare_boundaries(results, smv_dir, vtk_dir, smv):
    grids = smv['grids']
    vtk_files = vh.getVTKHDFFileList(vtk_dir, VTK_CHID)['BNDF']
    if len(vtk_files) == 0:
        results.missing('BNDF', VTK_CHID + '_BNDF.vtkhdf', 'file not found')
        return
    series = vh.readVTKHDFseries(vtk_files[0])
    parts = part_slices(series['partSizes'])
    traced = False

    for bf in sorted(fds.getFileList(smv_dir, SMV_CHID, 'bf')):
        name = os.path.basename(bf)
        with open(bf, 'rb') as f:
            qty, _, _, npatch = fds.parseBndfHeader(f)
            (_, patch_ds, patch_iors, patch_obsts, patch_meshes), _ = fds.parseBndfPatches(f, npatch)
        if npatch == 0:
            continue
        mesh = int(patch_meshes[0])
        item = '%s %s' % (name, qty)
        smv_times, patches, _ = fds.importBoundaryFile(bf, smvData=smv, gridNum=mesh-1)

        exterior = 0
        obst_patches = []
        for k in range(npatch):
            if patch_obsts[k] <= 0:
                exterior += 1
                continue
            xyz = node_coordinates(grids[mesh-1], patch_ds[k][3:])
            values = patches[k].data.reshape(-1, patches[k].data.shape[-1]).T
            obst_patches.append((xyz, values))
        if exterior > 0:
            results.missing('BNDF', item, '%d exterior patches are not written to VTKHDF'
                            % (exterior), 'SKIP')
        if len(obst_patches) == 0:
            continue

        # VTKHDF stores each mesh's obstruction patches as one part, in the
        # order of the Smokeview file, so the part is split patch by patch.
        found = None
        n_nodes = sum(len(xyz) for xyz, _ in obst_patches)
        for part in parts:
            if part.stop - part.start != n_nodes or qty not in series['data']:
                continue
            start = part.start
            indices = []
            for xyz, _ in obst_patches:
                index = match_points(xyz, series['points'][start:start+len(xyz)])
                if index is None:
                    break
                indices.append(start + index)
                start += len(xyz)
            if len(indices) == len(obst_patches):
                found = indices
                break
        if found is None:
            results.missing('BNDF', item, 'no VTKHDF part has these patches')
            continue

        # pyfdstools does not return the first Smokeview boundary frame (t=0),
        # so the VTKHDF file is expected to hold one more step.
        frames, frames_ok = frames_label(smv_times, series['times'], extra_vtk=1)
        steps = match_times(smv_times, series['times'])
        if steps is None or not frames_ok:
            results.missing('BNDF', item, 'frame times differ (%s)' % (frames))
            continue
        smv_values = np.concatenate([values for _, values in obst_patches], axis=1)
        vtk_values = series['data'][qty][steps][:, np.concatenate(found)]
        results.identical('BNDF', '%s, %d obstruction patches' % (item, len(obst_patches)),
                          frames, smv_values, vtk_values)

        if not traced and qty == 'WALL TEMPERATURE':
            hottest = int(np.argmax(smv_values.mean(axis=0)))
            x, y, z = np.concatenate([xyz for xyz, _ in obst_patches])[hottest]
            results.trace('Boundary %s, node (%.2f, %.2f, %.2f)' % (name, x, y, z),
                          'Wall temperature (C)', smv_times,
                          smv_values[:, hottest], vtk_values[:, hottest])
            traced = True


def soot_consistency(smv_bytes, vtk_bytes, k_dx):
    """Finds soot bytes the two encodings cannot both have produced.

    The VTKHDF byte is 254*(1-exp(-K*DX*rho)) and the Smokeview byte is
    254*rho/max(rho), the maximum taken over the mesh in that frame, both
    rounded to the nearest integer. Each VTKHDF byte is inverted to the
    interval of densities that round to it, which bounds both rho and the
    frame maximum. A point is inconsistent if no density in those bounds
    rounds to the Smokeview byte.

    Parameters
    ----------
    smv_bytes, vtk_bytes : array(NT, N)
        The bytes of each format at the same points and frames
    k_dx : float
        Mass extinction coefficient times the cell size, m3/kg

    Returns
    -------
    array(NT, N) of bool
        True where the two bytes are inconsistent
    """

    b = vtk_bytes.astype(np.float64)
    rho_lo = -np.log(1. - np.clip(b - 0.5, 0., 254.)/254.)/k_dx
    with np.errstate(divide='ignore'):
        rho_hi = np.where(b + 0.5 < 254., -np.log(1. - np.minimum(b + 0.5, 253.)/254.)/k_dx, np.inf)
    max_lo = rho_lo.max(axis=1, keepdims=True)
    max_hi = rho_hi.max(axis=1, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio_lo = np.where(np.isfinite(max_hi) & (max_hi > 0.), rho_lo/max_hi, 0.)
        ratio_hi = np.where(max_lo > 0., rho_hi/max_lo, np.inf)
    s = smv_bytes.astype(np.float64)
    smv_lo = np.clip(s - 0.5, 0., None)/254.
    smv_hi = np.minimum(s + 0.5, 254.)/254.
    eps = 1.e-9
    return (ratio_lo > smv_hi + eps) | (ratio_hi < smv_lo - eps)


def compare_smoke3d(results, smv_dir, vtk_dir, smv):
    grids = smv['grids']
    vtk_files = vh.getVTKHDFFileList(vtk_dir, VTK_CHID)['SM3D']
    if len(vtk_files) == 0:
        results.missing('SM3D', VTK_CHID + '_SM3D.vtkhdf', 'file not found')
        return
    series = vh.readVTKHDFsmoke3d(vtk_files[0])
    parts = part_slices(series['partSizes'])
    hrr_trace = {}

    for name, entry in sorted(smv['files']['SMOKF3D'].items()):
        qty = entry['QUANTITY']
        extinction = float(entry['LINETEXT'].split()[2])
        mesh = int(name[len(SMV_CHID)+1:].split('_')[0])
        item = '%s %s' % (name, qty)
        smv_times, frames = fds.readS3dFile(os.path.join(smv_dir, name))
        grid = grids[mesh-1]
        lims = [0, frames.shape[1]-1, 0, frames.shape[2]-1, 0, frames.shape[3]-1]
        xyz = node_coordinates(grid, lims)
        smv_bytes = frames.reshape(len(smv_times), -1)

        found = None
        if qty in series['data']:
            for part in parts:
                index = match_points(xyz, series['points'][part])
                if index is not None:
                    found = (part, index)
                    break
        if found is None:
            results.missing('SM3D', item, 'no VTKHDF part has these points')
            continue
        part, index = found
        frames_text, frames_ok = frames_label(smv_times, series['times'])
        steps = match_times(smv_times, series['times'])
        if steps is None or not frames_ok:
            results.missing('SM3D', item, 'frame times differ (%s)' % (frames_text))
            continue
        vtk_bytes = series['data'][qty][steps][:, part][:, index]

        if qty == 'HRRPUV' or extinction <= 0.:
            results.identical('SM3D', item, frames_text, smv_bytes, vtk_bytes)
        else:
            dx = float(grid[0][1, 1] - grid[0][0, 1])
            bad = soot_consistency(smv_bytes, vtk_bytes, extinction*dx)
            results.add('SM3D', item, frames_text, smv_bytes.size,
                        int(np.count_nonzero(bad)), np.nan, 'decoded bytes consistent')

        if qty == 'HRRPUV':
            hrr_trace[mesh] = (smv_times, smv_bytes.sum(axis=1), vtk_bytes.sum(axis=1))

    if len(hrr_trace) > 0:
        times = hrr_trace[min(hrr_trace)][0]
        smv_sum = sum(v[1] for v in hrr_trace.values())
        vtk_sum = sum(v[2] for v in hrr_trace.values())
        results.trace('Smoke3D HRRPUV, sum of bytes over all meshes', 'Sum of bytes',
                      times, smv_sum, vtk_sum)


def compare_particles(results, smv_dir, vtk_dir):
    smv_data, _ = fds.importParticles(smv_dir, SMV_CHID)
    vtk_data = vh.importVTKHDFParticles(vtk_dir, VTK_CHID)
    smv_tags = {int(tag): v for tag, v in smv_data['tags'].items()}
    vtk_tags = {int(tag): v for tag, v in vtk_data['tags'].items()}

    frames, frames_ok = frames_label(smv_data['times'], vtk_data['times'])
    steps = match_times(smv_data['times'], vtk_data['times'])
    results.add('PART', 'frame times', frames, len(smv_data['times']),
                0 if (steps is not None and frames_ok) else 1, np.nan, 'same frames')

    unmatched = set(smv_tags) ^ set(vtk_tags)
    results.add('PART', 'particle tags', '-', len(set(smv_tags) | set(vtk_tags)),
                len(unmatched), np.nan, 'same tags')

    common = sorted(set(smv_tags) & set(vtk_tags))
    history_mismatch = 0
    smv_xyz, vtk_xyz = [], []
    smv_qty, vtk_qty = {}, {}
    for tag in common:
        a, b = smv_tags[tag], vtk_tags[tag]
        if not np.array_equal(np.asarray(a['times'], dtype=np.float32),
                              np.asarray(b['times'], dtype=np.float32)):
            history_mismatch += 1
            continue
        smv_xyz.append(np.asarray(a['xyz'], dtype=np.float64))
        vtk_xyz.append(np.asarray(b['xyz'], dtype=np.float64))
        for key in a.keys():
            if key in ('times', 'xyz', 'class'):
                continue
            qty = key.split('(')[0]
            smv_qty.setdefault(qty, []).append(np.asarray(a[key], dtype=np.float64))
            vtk_qty.setdefault(qty, []).append(np.asarray(b[qty], dtype=np.float64)
                                               if qty in b else np.full(len(a[key]), np.nan))
    results.add('PART', 'particle time histories', '-', len(common), history_mismatch,
                np.nan, 'same output times per tag')
    if len(smv_xyz) > 0:
        results.identical('PART', 'positions', frames, np.concatenate(smv_xyz),
                          np.concatenate(vtk_xyz))
        for qty in sorted(smv_qty):
            results.identical('PART', qty, frames, np.concatenate(smv_qty[qty]),
                              np.concatenate(vtk_qty[qty]))

    def count(tags, times):
        counts = {float(t): 0 for t in np.asarray(times, dtype=np.float32)}
        for history in tags.values():
            for t in history['times']:
                counts[float(np.float32(t))] = counts.get(float(np.float32(t)), 0) + 1
        return np.array([counts[float(t)] for t in np.asarray(times, dtype=np.float32)])

    if steps is not None:
        results.trace('Particles, number in the domain', 'Particles', smv_data['times'],
                      count(smv_tags, smv_data['times']),
                      count(vtk_tags, vtk_data['times'])[steps])


def plot(results, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    n = len(results.traces)
    if n == 0:
        return
    ncols = 2
    nrows = (n + 1)//2
    fig, axes = plt.subplots(nrows, ncols, figsize=(11, 3.6*nrows), squeeze=False)
    for ax, (title, ylabel, times, smv, vtk) in zip(axes.flat, results.traces):
        ax.plot(times, smv, 'k-', label='Smokeview format (%s)' % (SMV_CHID))
        ax.plot(times, vtk, 'o', mfc='none', mec='tab:red', ms=5,
                label='VTKHDF format (%s)' % (VTK_CHID))
        ax.set_title(title, fontsize=10)
        ax.set_xlabel('Time (s)')
        ax.set_ylabel(ylabel)
        ax.legend(fontsize=8)
    for ax in list(axes.flat)[n:]:
        ax.set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--smv-dir', default=DEFAULT_DIR,
                        help='directory holding the %s output' % (SMV_CHID))
    parser.add_argument('--vtk-dir', default=DEFAULT_DIR,
                        help='directory holding the %s output' % (VTK_CHID))
    parser.add_argument('--out-dir', default=None,
                        help='where to write the summary and plot (default: --vtk-dir)')
    parser.add_argument('--no-plot', action='store_true', help='do not write the plot')
    args = parser.parse_args()
    out_dir = args.vtk_dir if args.out_dir is None else args.out_dir

    smv = fds.parseSMVFile(fds.getSmvFile(args.smv_dir, SMV_CHID))
    results = Results()
    compare_csv(results, args.smv_dir, args.vtk_dir, '_devc.csv')
    compare_csv(results, args.smv_dir, args.vtk_dir, '_hrr.csv')
    compare_slices(results, args.smv_dir, args.vtk_dir, smv['grids'])
    compare_boundaries(results, args.smv_dir, args.vtk_dir, smv)
    compare_smoke3d(results, args.smv_dir, args.vtk_dir, smv)
    compare_particles(results, args.smv_dir, args.vtk_dir)

    table = results.table()
    with pd.option_context('display.width', 200, 'display.max_colwidth', 70):
        print(table.to_string(index=False))
    table.to_csv(os.path.join(out_dir, 'vtkhdf_compare_summary.csv'), index=False)
    if not args.no_plot:
        plot(results, os.path.join(out_dir, 'vtkhdf_compare.png'))

    failed = int((table['Result'] == 'FAIL').sum())
    print('\n%d comparisons: %d passed, %d failed, %d not compared'
          % (len(table), int((table['Result'] == 'PASS').sum()), failed,
             int((table['Result'] == 'SKIP').sum())))
    return 1 if failed > 0 else 0


if __name__ == '__main__':
    sys.exit(main())
