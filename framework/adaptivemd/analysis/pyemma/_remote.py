##############################################################################
# adaptiveMD: A Python Framework to Run Adaptive Molecular Dynamics (MD)
#             Simulations on HPC Resources
# Copyright 2017 FU Berlin and the Authors
#
# The remote function called by PyEMMAAnalysis via the RPC PythonTask.
# Based on the (archived) master-branch implementation, modernised for the
# current PyEMMA 2.x API. All returned values are JSON serialisable
# (lists instead of numpy arrays) because the result is written to
# `output.json` with ujson and stored in the project database.
##############################################################################
from __future__ import print_function

from datetime import datetime

#  #TODO --> upgrade remote_analysis structure to accommodate
#            model / analysis variations ...
#            should take set of pars and func name args
#            --> pull func: have required pars, optional pars
#                --> pull pars from args pool


def remote_analysis(
        trajectories,
        traj_name='output.dcd',
        selection=None,
        features=None,
        topfile='input.pdb',
        tica_weights='empirical',
        tica_lag=2,
        tica_dim=2,
        tica_stride=2,
        msm_states=5,
        msm_lag=2,
        clust_stride=2):
    """
    Remote analysis function to be called by the RPC Python call

    Parameters
    ----------
    trajectories : Sized of `Trajectory`
        a list of `Trajectory` objects
    traj_name : str
        name of the trajectory file with the trajectory directory given
    selection : str
        an atom subset selection string as used in mdtraj .select
    features : dict, list<dict>, or None
        A feature descriptor, or list thereof. Each features dict is
        used to add exactly one feature to PyEMMA's MDFeaturizer.
        The features dict may contain only 1 or 2 entries. One entry
        must be the name of an MDFeaturizer method 'add_xxx'. The
        contents are either None (implied in 1.), or a list/tuple
        of explicit positional arguments for 'methodname'.

        1. {methodname: [attr1, attr2, ...]}
        2. {methodname: {attr1: <contents>}}
        3. {methodname: [{attr1: <contents>}, {attr2: <contents>}]}
        4. [{method1: <contents>}, {method2: <contents>}]

        The attributes are results of method calls on the MDFeaturizer,
        such as 'select_backbone' to provide arguments for the 'methodname'
        call. All function calls are to the featurizer object! The
        dicts storing 'attrN' follow the same design as the outer method,
        since these dicts are used identically to call methods of
        the MDFeaturizer object.
        If a list is given as in 4., each element is considered to be a
        feature descriptor. If None (default) all coordinates will be
        added as features (.add_all())
        The optional second entry in a features dict is used to specify
        keyword arguments to the methods. The key for this entry must
        be 'kwargs', and its value must be a dict of key-value pairs
        corresponding to argument names, and the values to pass.

    topfile : `File`
        a reference to the full topology `.pdb` file used in pyemma
    tica_weights : str or array
        reweighting method for the tICA calculation ('empirical',
        'uniform' or an explicit weight array)
    tica_lag : int
        the lagtime used for tICA
    tica_dim : int
        number of dimensions used in tICA
    tica_stride : int
        a stride to be used in the tICA calculation
    msm_states : int
        number of microstates used for the MSM
    msm_lag : int
        lagtime used for the MSM construction
    clust_stride : int
        a stride used when determining cluster centers

    Returns
    -------
    dict
        all relevant information about the computed MSM (input
        statistics, tICA, clustering, MSM) in JSON-safe form

    Examples
    --------

    The features_dict has multiple structures to create different call
    signatures on the PyEMMA MD Featurizer.

        {'add_backbone_torsions': None}
        -> feat.add_backbone_torsions()

        {'add_distances': [ [[0,10], [2,20]] ]}
        -> feat.add_distances([[0,10], [2,20]])

        {'add_inverse_distances': [
            { 'select_backbone': None } ]}
        -> feat.add_inverse_distances(select_backbone())

        {'add_residue_mindist': None,
         'kwargs': {'threshold': 0.6, 'scheme': 'ca'}}
        -> feat.add_residue_mindist(threshold=0.6, scheme='ca')

        {'add_distances': [ [1,2,3,4] ],
         'kwargs': {'indices2': [10,11,12,13]}}
        -> feat.add_distances([1,2,3,4], indices2=[10,11,12,13])
    """
    import os

    import numpy as np
    import pyemma
    import mdtraj as md

    pdb = md.load(topfile)
    topology = pdb.topology

    # number of MSM eigendimensions to save
    d = 10

    if selection:
        topology = topology.subset(topology.select(selection_string=selection))

    feat = pyemma.coordinates.featurizer(topology)

    if features:
        def apply_feat_part(featurizer, parts):
            if isinstance(parts, dict):

                items = list(parts.items())
                if len(items) == 1:
                    func, attributes = items[0]
                    kwargs = dict()

                elif len(items) == 2:
                    if items[0][0] == 'kwargs':
                        func, attributes = items[1]
                        key, kwargs = items[0]

                    elif items[1][0] == 'kwargs':
                        func, attributes = items[0]
                        key, kwargs = items[1]

                    for k, v in kwargs.items():
                        if isinstance(v, dict):

                            _func, _attr = list(v.items())[0]
                            _f = getattr(featurizer, _func)
                            if _attr is None:
                                idc = _f()

                            elif isinstance(_attr, (list, tuple)):
                                idc = _f(*apply_feat_part(featurizer,
                                         _attr))

                            kwargs[k] = idc

                assert isinstance(kwargs, dict)
                f = getattr(featurizer, func)

                if attributes is None:
                    return f(**kwargs)

                elif isinstance(attributes, (list, tuple)):
                    return f(*apply_feat_part(featurizer, attributes),
                             **kwargs)
                else:
                    return f(apply_feat_part(featurizer, attributes),
                             **kwargs)

            elif isinstance(parts, (list, tuple)):
                return [apply_feat_part(featurizer, q)
                        for q in parts]
            else:
                return parts

        apply_feat_part(feat, features)

    else:
        feat.add_all()

    pyemma.config.show_progress_bars = False

    print('#trajectories :', len(trajectories))

    files = [os.path.join(t, traj_name) for t in trajectories]
    inp = pyemma.coordinates.source(files, feat)

    # -- tICA --------------------------------------------------------------
    # PyEMMA 2.x functional API: tica(data, lag=..., dim=..., weights=...,
    # stride=...). Older 2.x used the keyword `lagtime`.
    try:
        tica_obj = pyemma.coordinates.tica(
            inp, lag=tica_lag, weights=tica_weights,
            dim=tica_dim, kinetic_map=True, stride=tica_stride)
    except TypeError:
        tica_obj = pyemma.coordinates.tica(
            inp, lagtime=tica_lag, dim=tica_dim,
            kinetic_map=True, stride=tica_stride)

    print('tica is done', datetime.now())

    y = tica_obj.get_output()

    # -- clustering --------------------------------------------------------
    if msm_states is None:
        msm_states = 5

    cl = pyemma.coordinates.cluster_kmeans(
        data=y, k=msm_states, max_iter=50, stride=clust_stride)

    print('clustering is done', datetime.now())

    # -- MSM ---------------------------------------------------------------
    m = pyemma.msm.estimate_markov_model(cl.dtrajs, msm_lag)

    print('MSM estimation is done', datetime.now())

    clust_k = cl.clustercenters.shape[0]

    def _eig(msm, dim):
        try:
            return np.asarray(msm.eigenvalues(dim)).tolist()
        except TypeError:
            return np.asarray(msm.eigenvalues)[:dim].tolist()

    def _evec(msm, attr, dim):
        fn = getattr(msm, attr)
        try:
            return np.asarray(fn(dim)).tolist()
        except TypeError:
            return np.asarray(fn)[:dim].tolist()

    data = {
        'input': {
            'n_atoms':        int(topology.n_atoms),
            'frames':         int(inp.n_frames_total()),
            'n_trajectories': int(inp.number_of_trajectories()),
            'lengths':        np.asarray(inp.trajectory_lengths()).tolist(),
            'selection':      selection,
        },
        'features': {
            'features':   features,
            'n_features': int(inp.dimension()),
        },
        'tica': {
            'dimension':    int(tica_obj.dimension()),
            'lagtime':      int(tica_lag),
            'eigenvalues':  np.asarray(tica_obj.eigenvalues).tolist(),
            'eigenvectors': np.asarray(tica_obj.eigenvectors).tolist(),
        },
        'clustering': {
            'k':       int(clust_k),
            'dtrajs':  [list(map(int, t)) for t in cl.dtrajs],
            'centers': np.asarray(cl.clustercenters).tolist(),
        },
        'msm': {
            'lagtime':        int(msm_lag),
            'P':              np.asarray(m.P).tolist(),
            'C':              np.asarray(m.count_matrix_full).tolist(),
            'eigenvalues':    _eig(m, d),
            'l_eigenvectors': _evec(m, 'eigenvectors_left', d),
            'r_eigenvectors': _evec(m, 'eigenvectors_right', d),
        }
    }

    return data
