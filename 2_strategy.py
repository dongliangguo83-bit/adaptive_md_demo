"""
Step 2 -- the adaptive sampling strategy.

An AdaptiveMD *strategy* is just a Python **generator function**. Each
`yield` hands back a condition (a callable -- or a list of callables --
that returns True while the underlying work is still running). The
framework's `ExecutionPlan` calls the generator once per trigger; the
generator resumes after every `yield` once all the yielded conditions
have evaluated to True.

The strategy implemented here:

    phase 0 (exploration)
        launch a few short trajectories from the initial PDB
        build the first MSM  (featurise -> tICA -> k-means -> MSM)

    phase 1 (active sampling, repeated)
        a. ask the latest MSM for the *least sampled* conformations
           (`project.find_ml_next_frame`, i.e. the inverse equilibrium
           distribution) and branch new trajectories from those frames
           (`project.new_ml_trajectory`)
        b. rebuild the MSM on the full data set
        c. stop early once the convergence criterion is met

Replace `msm_converged` with your own criterion (e.g. a
Chapman--Kolmogorov test, an implied-timescale plateau, or a
Perron--Frobenius gap check) to get a physically meaningful stopping
rule. With the default settings the strategy runs a fixed number of
loops -- which is what you want for a first demo run.
"""
import numpy as np


# ---------------------------------------------------------------------------
# convergence criterion
# ---------------------------------------------------------------------------
def msm_converged(project, min_total_counts=200, require_ergodic=False):
    """
    A deliberately simple convergence check on the latest MSM.

    min_total_counts : int
        the MSM count matrix must contain at least this many counts
        (i.e. we have enough data to estimate transitions)
    require_ergodic : bool
        if True, all off-diagonal count matrix entries must be non-zero
        (every state is reachable from every other state). For real
        systems prefer a proper CHAPMAN-KOLMOGOROV test instead.
    """
    if len(project.models) == 0:
        return False

    model = project.models.last
    c = np.asarray(model['msm']['C'])
    total = int(c.sum())

    if total < min_total_counts:
        return False

    if require_ergodic:
        offdiag = c - np.diag(np.diag(c))
        if (offdiag == 0).any():
            return False

    return True


def adaptive_strategy(project, engine, pdb_file, modeller,
                      initial_trajs=4, initial_length=200,
                      n_loops=3, loop_trajs=4, loop_length=200,
                      n_pick=None,
                      tica_lag=2, tica_dim=2,
                      msm_states=5, msm_lag=2,
                      min_total_counts=200,
                      require_ergodic=False):
    """
    Adaptive active-sampling strategy (see module docstring).

    Parameters
    ----------
    project : `Project`
    engine : `OpenMMEngine`
    pdb_file : `File`
        the initial structure to start from
    modeller : `PyEMMAAnalysis`
    initial_trajs / initial_length : int
        number of trajectories / frames (engine steps) for the
        exploration phase
    n_loops : int
        number of active-sampling rounds
    loop_trajs / loop_length : int
        trajectories per round / frames per trajectory
    n_pick : int
        number of frames the MSM is asked to pick (default: loop_trajs)
    tica_lag / tica_dim / msm_states / msm_lag
        MSM construction parameters passed to `modeller.execute`
    min_total_counts / require_ergodic
        convergence criterion parameters
    """
    if n_pick is None:
        n_pick = loop_trajs

    msm_kwargs = dict(
        tica_lag=tica_lag, tica_dim=tica_dim,
        msm_states=msm_states, msm_lag=msm_lag)

    # ------------------------------------------------------------------
    # phase 0: exploration from the initial structure
    # ------------------------------------------------------------------
    trajs = project.new_trajectory(
        pdb_file, initial_length, engine, number=initial_trajs)
    tasks = [engine.run(t) for t in trajs]
    project.queue(tasks)

    print('[strategy] phase 0: %d x %d steps exploration from PDB'
          % (len(trajs), initial_length))
    yield [t.is_done for t in tasks]

    # only trajectories that actually exist (skip failed runs)
    existing = [t for t in project.trajectories if t.exists]
    if len(existing) == 0:
        print('[strategy] no finished trajectories - strategy aborts')
        return
    task = modeller.execute(existing, **msm_kwargs)
    project.queue(task)
    print('[strategy] building initial MSM on %d trajectories' % len(existing))
    yield task.is_done

    # ------------------------------------------------------------------
    # phase 1: active sampling loop
    # ------------------------------------------------------------------
    for loop in range(1, n_loops + 1):
        if msm_converged(project, min_total_counts, require_ergodic):
            print('[strategy] MSM converged after %d active rounds '
                  '(criterion: min_total_counts=%d, require_ergodic=%s)'
                  % (loop - 1, min_total_counts, require_ergodic))
            return

        trajs = project.new_ml_trajectory(engine, loop_length,
                                          number=loop_trajs)
        if len(trajs) == 0:
            # no usable frame picked (e.g. model missing or no full-
            # coordinate frames yet) -- fall back to random starts
            print('[strategy] round %d: no ML picks, starting from PDB'
                  % loop)
            trajs = project.new_trajectory(
                pdb_file, loop_length, engine, number=loop_trajs)

        tasks = [engine.run(t) for t in trajs]
        project.queue(tasks)
        print('[strategy] round %d: %d x %d steps from picked frames'
              % (loop, len(trajs), loop_length))
        yield [t.is_done for t in tasks]

        existing = [t for t in project.trajectories if t.exists]
        if len(existing) == 0:
            print('[strategy] no finished trajectories - strategy aborts')
            return
        task = modeller.execute(existing, **msm_kwargs)
        project.queue(task)
        print('[strategy] round %d: rebuilding MSM on %d trajectories'
              % (loop, len(existing)))
        yield task.is_done
