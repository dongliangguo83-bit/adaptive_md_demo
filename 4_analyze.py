#!/usr/bin/env python
"""
Step 4 -- summarise the latest MSM of the project.

Prints the input statistics, the transition matrix P, the implied
timescales and the count-matrix quality of the most recent model, and
optionally exports P / timescales / counts to CSV.

Usage:
    python 4_analyze.py [--project alanine-demo]
                        [--dblocation localhost:27017]
                        [--export-dir out/]
"""
import argparse
import math
import os
import sys

import numpy as np


def timescales_from_eigenvalues(eigenvalues, lagtime, frame_time_fs=2.0):
    """implied timescales tau_i = -lagtime / ln|lambda_i| (in frames, then fs)"""
    out = []
    for i in range(1, len(eigenvalues)):
        val = abs(eigenvalues[i])
        if val < 1e-12:
            out.append(np.inf)
        elif val >= 1.0 - 1e-12:
            out.append(np.nan)  # lambda == 1 is the stationary mode
        else:
            out.append(-lagtime / math.log(val))
    return np.asarray(out) * frame_time_fs  # time step is 2 fs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project', default='alanine-demo')
    ap.add_argument('--dblocation', default='localhost:27017')
    ap.add_argument('--export-dir', default=None,
                    help='export P / timescales / counts to CSV in this folder')
    args = ap.parse_args()

    from adaptivemd import Project
    from adaptivemd.mongodb import MongoDBStorage

    MongoDBStorage.set_location(args.dblocation)
    project = Project(args.project)

    if len(project.models) == 0:
        sys.exit('no models in project `%s` - run 3_run.py first' % args.project)

    model = project.models.last
    data = model.data
    inp = data['input']
    feat = data['features']
    tica = data['tica']
    clu = data['clustering']
    msm = data['msm']

    P = np.asarray(msm['P'])
    C = np.asarray(msm['C'])
    lag = msm['lagtime']

    print('=' * 64)
    print('Latest MSM of project `%s`' % args.project)
    print('=' * 64)
    print('trajectories :', inp['n_trajectories'],
          '   lengths:', inp['lengths'])
    print('total frames :', inp['frames'])
    print('atoms        :', inp['n_atoms'], ' (selection: %s)' % inp['selection'])
    print('features     : %d   (descriptor: %s)' % (
        feat['n_features'], feat['features']))
    print('tICA         : dim %d, lag %d' % (tica['dimension'], tica['lagtime']))
    print('clustering   : k = %d' % clu['k'])
    print('MSM lagtime  : %d frames (%.1f fs)' % (lag, lag * 2.0))

    print('\nTransition matrix P:')
    np.set_printoptions(precision=4, suppress=True, linewidth=100)
    print(P)

    counts_row = C.sum(axis=1)
    total = int(C.sum())
    print('\nCounts per state     :', counts_row.tolist(),
          '   (total %d)' % total)
    offdiag = C - np.diag(np.diag(C))
    n_missing = int((offdiag == 0).sum() // 2)
    ergodic = 'YES' if n_missing == 0 else 'NO (%d missing off-diagonal pairs)' % n_missing
    print('Ergodic (fully connected):', ergodic)

    eig = np.asarray(msm.get('eigenvalues', []))
    if eig.size > 1:
        ts = timescales_from_eigenvalues(eig, lag)
        print('\nImplied timescales (fs):')
        for i, t in enumerate(ts[:5], start=1):
            if not math.isinf(t) and not (isinstance(t, float) and math.isnan(t)):
                print('  tau_%d = %10.3e' % (i, t))
            else:
                print('  tau_%d =      %s' % (i, t))

    if args.export_dir:
        os.makedirs(args.export_dir, exist_ok=True)
        np.savetxt(os.path.join(args.export_dir, 'P.csv'), P,
                   delimiter=',', header='to_state_0,to_state_1,...',
                   comments='')
        np.savetxt(os.path.join(args.export_dir, 'C.csv'), C,
                   delimiter=',', header='from_state_0,from_state_1,...',
                   comments='')
        if eig.size > 1:
            np.savetxt(os.path.join(args.export_dir, 'timescales.csv'),
                       timescales_from_eigenvalues(eig, lag).reshape(-1, 1),
                       delimiter=',', header='tau_frames_fs', comments='')
        print('\nExported CSV files to %s' % args.export_dir)

    project.close()


if __name__ == '__main__':
    main()
