#!/usr/bin/env python
"""
The native AdaptiveMD worker.

Run this as its own process (3_run.py does that for you) -- the worker
polls the MongoDB for queued tasks, executes them in its own sandbox
folder and reports the results back to the project database.
"""
import argparse

from adaptivemd import Project, Worker
from adaptivemd.mongodb import MongoDBStorage


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project', default='alanine-demo')
    ap.add_argument('--dblocation', default='localhost:27017')
    ap.add_argument('--sleep', type=int, default=2,
                    help='polling interval for new jobs in seconds')
    ap.add_argument('--generators', default=None,
                    help='comma separated list of generator names to serve')
    ap.add_argument('--verbose', action='store_true')
    args = ap.parse_args()

    MongoDBStorage.set_location(args.dblocation)

    project = Project(args.project)
    generators = (args.generators.split(',')
                  if args.generators else None)

    worker = Worker(
        sleep=args.sleep,
        verbose=args.verbose,
        generators=generators,
        heartbeat=10,
    )
    project.workers.add(worker)
    worker.create(project)

    print('worker `%s` attached to project `%s` (db: %s)'
          % (worker.__uuid__, project.name, MongoDBStorage._db_url))
    worker.run()


if __name__ == '__main__':
    main()
