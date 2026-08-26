#!/usr/bin/env python
"""
Step 3 -- run the adaptive project.

This script
  1. opens the project (created by 1_setup_project.py)
  2. starts a native worker as a separate process
  3. attaches the adaptive strategy (2_strategy.py) to the project
  4. waits (triggering the event loop) until the strategy finishes
  5. shuts the worker down and prints a short summary

Usage:
    python 3_run.py [--project alanine-demo] [--dblocation localhost:27017]
                    [--initial-trajs 4] [--initial-length 200]
                    [--n-loops 3] [--loop-trajs 4] [--loop-length 200]
                    [--msm-states 5] [--msm-lag 2] [--tica-lag 2]
                    [--min-total-counts 200] [--require-ergodic]
                    [--timeout 0] [--poll 5]
"""
import argparse
import importlib
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# the module name starts with a digit -> import via importlib
strategy_mod = importlib.import_module('2_strategy')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--project', default='alanine-demo')
    ap.add_argument('--dblocation', default='localhost:27017')
    ap.add_argument('--initial-trajs', type=int, default=4)
    ap.add_argument('--initial-length', type=int, default=200)
    ap.add_argument('--n-loops', type=int, default=3)
    ap.add_argument('--loop-trajs', type=int, default=4)
    ap.add_argument('--loop-length', type=int, default=200)
    ap.add_argument('--msm-states', type=int, default=5)
    ap.add_argument('--msm-lag', type=int, default=2)
    ap.add_argument('--tica-lag', type=int, default=2)
    ap.add_argument('--tica-dim', type=int, default=2)
    ap.add_argument('--min-total-counts', type=int, default=200)
    ap.add_argument('--require-ergodic', action='store_true',
                    help='only stop early when the MSM count matrix is fully connected')
    ap.add_argument('--timeout', type=int, default=0,
                    help='max wall time in seconds (0 = no limit)')
    ap.add_argument('--poll', type=int, default=5,
                    help='event-loop polling interval in seconds')
    args = ap.parse_args()

    from adaptivemd import Project
    from adaptivemd.mongodb import MongoDBStorage

    MongoDBStorage.set_location(args.dblocation)
    project = Project(args.project)

    engine = project.generators['openmm']
    modeller = project.generators['pyemma']
    pdb_file = project.files['initial_pdb']

    # ------------------------------------------------------------------
    # start the native worker in its own process
    # ------------------------------------------------------------------
    worker_cmd = [
        sys.executable,
        os.path.join(HERE, 'worker_main.py'),
        '--project', args.project,
        '--dblocation', args.dblocation,
    ]
    log_path = os.path.join(HERE, 'worker.log')
    worker_log = open(log_path, 'w')
    # make sure the worker's task scripts (`python ...`) use the same
    # interpreter/environment as this script (tasks are run in bash)
    env = dict(os.environ)
    env['PATH'] = os.path.dirname(os.path.abspath(sys.executable)) + os.pathsep + env.get('PATH', '')
    proc = subprocess.Popen(worker_cmd, stdout=worker_log,
                            stderr=subprocess.STDOUT, env=env)
    print('worker started (pid %d, log: %s)' % (proc.pid, log_path))

    # ------------------------------------------------------------------
    # attach the adaptive strategy and wait
    # ------------------------------------------------------------------
    project.add_event(strategy_mod.adaptive_strategy(
        project, engine, pdb_file, modeller,
        initial_trajs=args.initial_trajs,
        initial_length=args.initial_length,
        n_loops=args.n_loops,
        loop_trajs=args.loop_trajs,
        loop_length=args.loop_length,
        tica_lag=args.tica_lag,
        tica_dim=args.tica_dim,
        msm_states=args.msm_states,
        msm_lag=args.msm_lag,
        min_total_counts=args.min_total_counts,
        require_ergodic=args.require_ergodic,
    ))

    start = time.time()
    try:
        while not project.events_done():
            if args.timeout and (time.time() - start) > args.timeout:
                print('TIMEOUT reached -- aborting.')
                break
            if proc.poll() is not None:
                print('ERROR: worker process died '
                      '(see %s) -- aborting.' % log_path)
                break
            project.trigger()
            n_traj = len(project.trajectories)
            n_model = len(project.models)
            n_task = len(project.tasks)
            n_running = sum(1 for t in project.tasks if t.state == 'running')
            sys.stdout.write(
                '\r[run] t=%6ds  trajectories=%2d  models=%d  '
                'tasks=%d (running=%d)  ' % (
                    int(time.time() - start), n_traj, n_model, n_task, n_running))
            sys.stdout.flush()
            time.sleep(args.poll)
    except KeyboardInterrupt:
        print('\ninterrupted -- shutting down worker.')
    finally:
        print()
        # shut the worker down
        try:
            for w in project.workers:
                if w.state not in ('down', 'dead'):
                    w.execute('shutdown')
        except Exception as e:
            print('could not signal worker shutdown via DB:', e)
        try:
            proc.wait(timeout=60)
        except subprocess.TimeoutExpired:
            proc.kill()
        worker_log.close()
        n_traj = len(project.trajectories)
        n_model = len(project.models)
        project.close()
        print('done. trajectories: %d, models: %d (details in %s)'
              % (n_traj, n_model, log_path))
        print('Next: python 4_analyze.py')


if __name__ == '__main__':
    main()
