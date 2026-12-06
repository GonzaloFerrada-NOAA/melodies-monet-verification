#!/usr/bin/env python
# coding: utf-8
#==============================================================================
# melodies_monet_analysis.py -- MELODIES-MONET for ONE platform and ONE species.
# Models and obs are opened and paired ONCE; then stats and every plot group
# are run from that same paired data (no re-reading of large model grids).
#
# Usage (from melodies-monet.sh, run inside the species scratch dir):
#   melodies_monet_analysis.py PLATFORM SPECIES STATUS_FILE PLOT_YAML [PLOT_YAML ...]
#
#   control.yaml  (cwd)  analysis + model + obs + variables blocks (no stats/plots)
#   PLOT_YAML            filled plot templates, named <plot_type>.yaml; their
#                        'stats:' / 'plots:' blocks are merged here (so the
#                        templates can keep their own 'plots:' header)
#   STATUS_FILE          one line appended per plot type: <species> <plot_type> <status>
#
# Failure handling: each plot group runs in its own try/except, so one failing
# plot doesn't stop the others. A failure while opening/pairing data ends the
# script (non-zero exit); melodies-monet.sh then marks unreported plot types FAILED.
#==============================================================================

# Non-interactive matplotlib backend (no display on compute nodes)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from melodies_monet import driver
import os
import sys
import glob
import re
import time
import traceback
import dask
import yaml

if len(sys.argv) < 5:
    sys.exit("Usage: melodies_monet_analysis.py PLATFORM SPECIES STATUS_FILE PLOT_YAML [PLOT_YAML ...]")

platform    = sys.argv[1]          # 'airnow' 'aeronet' 'openaq' 'metar'
species     = sys.argv[2]          # obs species name, e.g. 'PM2.5' (status file only)
status_file = sys.argv[3]
plot_files  = sys.argv[4:]

print("Hello from melodies_monet_analysis")
print(f"    platform   = {platform}")
print(f"    species    = {species}")
print(f"    plot files = {plot_files}")


def record(plot_type, status):
    """Append one status line (same format as record() in melodies-monet.sh)."""
    with open(status_file, 'a') as f:
        f.write(f"{species:<12} {plot_type:<18} {status}\n")


def elapsed(t0):
    return f"{time.time() - t0:.1f} s"


def rename_outputs(an, platform):
    """Rename MM outputs to <dataset>_<var>_<start>_<end>_<region>_<what>[_<extra>].<ext>
    (no spaces). MM names are rebuilt from control_dict, so nothing is parsed by guessing.
    Only the plot groups / stats currently in an.control_dict are renamed."""
    out = an.output_dir
    s_mm, e_mm = (t.strftime('%Y-%m-%d_%H') for t in (an.start_time, an.end_time))  # MM's date stamps
    s, e = (t.strftime('%Y%m%d%H') for t in (an.start_time, an.end_time))           # our date stamps
    obs_vars = list(dict.fromkeys(v for p in an.paired.values() for v in p.obs_vars))
    slug = lambda x: re.sub(r'[^A-Za-z0-9.\-]+', '_', x.strip()).strip('_').lower()   # 'Hit Rate' -> 'hit_rate'

    def move(src, var, dname, what, extras, ext):
        parts = [platform, var, s, e, dname, what] + [x for x in extras if x]
        dst = os.path.join(out, '_'.join(parts) + ext)
        os.replace(src, dst)                                   # overwrites on reruns
        print('renamed:', os.path.basename(src), '->', os.path.basename(dst))

    # Plot groups: <grp>.<type>.<var>.<start>.<end>.<dtype>.<dname>[.<extra>...].<ext>
    for grp, gd in an.control_dict.get('plots', {}).items():
        for var in obs_vars:
            for dtype, dname in zip(gd['domain_type'], gd['domain_name']):
                prefix = os.path.join(out, f"{grp}.{gd['type']}.{var}.{s_mm}.{e_mm}.{dtype}.{dname}")
                for src in glob.glob(glob.escape(prefix) + '*'):
                    root, ext = os.path.splitext(src)                        # ext from full path: '.png'
                    rest = root[len(prefix):]                                # '', '.Hit Rate', '.aeronet_rrfs-netcdf'
                    extras = [x.removeprefix(f"{platform}_") for x in rest.strip('.').split('.')]  # pair label -> model label
                    what = gd['type']
                    if what == 'csi':                                         # score name replaces 'csi'
                        what, extras = slug(gd.get('score_name', 'csi')), []
                    move(src, var, dname, what, [slug(x) for x in extras], ext)

    # Stats: stats.<var>.<dtype>.<dname>.<start>.<end>.<ext>  (.png/.csv/.txt)
    st = an.control_dict.get('stats', {})
    for var in obs_vars:
        for dtype, dname in zip(st.get('domain_type', []), st.get('domain_name', [])):
            prefix = os.path.join(out, f"stats.{var}.{dtype}.{dname}.{s_mm}.{e_mm}")
            for src in glob.glob(glob.escape(prefix) + '.*'):
                move(src, var, dname, 'stats', [], os.path.splitext(src)[1])


#------------------------------------------------------------------------------
# Merge the plot templates: plot types in the order given, and their groups.
#   plot_types : ['stats', 'ts_regional', ...]
#   groups     : {grp_name: (plot_type, grp_cfg)}   (csi.yaml has 3 groups)
#   stats_cfg  : the 'stats:' block (None if 'stats' not requested)
#------------------------------------------------------------------------------
plot_types, groups, stats_cfg = [], {}, None
for f in plot_files:
    ptype = os.path.splitext(os.path.basename(f))[0]      # 'csi.yaml' -> 'csi'
    plot_types.append(ptype)
    with open(f) as fh:
        d = yaml.safe_load(fh) or {}
    if 'stats' in d:
        stats_cfg = d['stats']
    for grp, gd in (d.get('plots') or {}).items():
        key = grp if grp not in groups else f"{grp}_{ptype}"   # group names must be unique
        if key != grp:
            print(f"WARNING: group '{grp}' in {f} already used, renamed to '{key}'")
        groups[key] = (ptype, gd)

#------------------------------------------------------------------------------
# Driver: read control.yaml (analysis + model + obs + variables)
#------------------------------------------------------------------------------
an = driver.analysis()
an.control = 'control.yaml'
an.read_control()

dask.config.set(**{'array.slicing.split_large_chunks': True})

#------------------------------------------------------------------------------
# Open models (once)
#------------------------------------------------------------------------------
t0 = time.time()
an.open_models()

# --- Make generic (non-native mod_type) model datasets MONET-ready -------------
# Our converter writes surface-only (time, y, x) files with lat/lon coords.
# MONET pairing expects latitude/longitude coords and a 'z' dimension.
for label, m in an.models.items():
    ds = m.obj
    ren = {k: v for k, v in {"lat": "latitude", "lon": "longitude"}.items() if k in ds.variables}
    if ren:
        ds = ds.rename(ren)                     # lat/lon -> latitude/longitude

    # Keep only the model variables mapped to obs in control.yaml (+ lat/lon if they
    # are data variables). Must happen BEFORE expand_dims: on a non-dask dataset
    # expand_dims reads every variable it touches into memory.
    mapping = an.control_dict['model'][label]['mapping']          # {obs_label: {modvar: obsvar}}
    mapped = [v for pairs in mapping.values() for v in pairs]      # model var names
    keep = mapped + [c for c in ("latitude", "longitude") if c in ds.data_vars]
    ds = ds[keep]                               # coordinates are kept automatically

    if "z" not in ds.dims:
        ds = ds.expand_dims("z", axis=1)        # (time,y,x) -> (time,z,y,x); loads only `keep`
    m.obj = ds
    print(f"MONET-ready: {label} vars={keep} dims={dict(ds.sizes)}")
print(f"Models opened: {elapsed(t0)}")

print(an.start_time)
print(an.end_time)

#------------------------------------------------------------------------------
# Open obs and pair (once)
#------------------------------------------------------------------------------
t0 = time.time()
an.open_obs()
print("Pairing...")
an.pair_data()
print(f"Obs opened and paired: {elapsed(t0)}")

# Save paired data to netCDF (analysis.save -> output_dir_save), once per species
t0 = time.time()
try:
    print('Saving paired data...')
    an.save_analysis()
    print(f"Paired data saved: {elapsed(t0)}")
except Exception:
    traceback.print_exc()
    print("WARNING: saving paired data failed, continuing with stats/plots")

#------------------------------------------------------------------------------
# Stats and plots, one plot type at a time. control_dict holds ONLY the block
# being run (like the old one-control.yaml-per-plot-type runs), so stats()
# and plotting() never see other groups, and rename_outputs() only renames
# the files that block just wrote.
#------------------------------------------------------------------------------
for ptype in plot_types:
    print(f"=== {species} {ptype}: starting {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    t0 = time.time()
    an.control_dict.pop('plots', None)
    an.control_dict.pop('stats', None)

    if ptype == 'stats':
        if stats_cfg is None:
            record(ptype, "FAILED (no 'stats:' block in template)")
            continue
        an.control_dict['stats'] = stats_cfg
        try:
            print('Doing stats...')
            an.stats()
            rename_outputs(an, platform)
            record(ptype, "SUCCESS")
            print(f"=== {species} {ptype}: done ({elapsed(t0)})")
        except Exception as err:
            traceback.print_exc()
            record(ptype, f"FAILED ({type(err).__name__})")
            print(f"=== {species} {ptype}: FAILED, continuing")
        finally:
            plt.close('all')                    # free figure memory between plot types
        continue

    grps = [g for g, (p, _) in groups.items() if p == ptype]
    if not grps:
        record(ptype, "FAILED (no 'plots:' groups in template)")
        continue

    failed = []
    for grp in grps:                            # csi: CSI, Hit Rate, False Alarm Rate
        an.control_dict['plots'] = {grp: groups[grp][1]}
        try:
            print(f'Plotting {grp} ({ptype})...')
            an.plotting()
            rename_outputs(an, platform)
        except Exception as err:
            traceback.print_exc()
            failed.append(f"{grp}:{type(err).__name__}")
        finally:
            plt.close('all')

    if failed:
        record(ptype, f"FAILED ({' '.join(failed)})")
        print(f"=== {species} {ptype}: FAILED ({' '.join(failed)}), continuing")
    else:
        record(ptype, "SUCCESS")
        print(f"=== {species} {ptype}: done ({elapsed(t0)})")

# Exit 0 once every requested plot type has a status line (failures included);
# melodies-monet.sh reads the outcome from the status file.
sys.exit(0)