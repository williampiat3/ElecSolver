import numpy as np
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components
from collections import namedtuple

SolutionFrequency = namedtuple("ComplexSolution",["intensities","potentials","intensities_sources"])
SolutionTemporal = namedtuple("RealSolution",["intensities_coil","intensities_res","intensities_capa","potentials","intensities_sources"])

GradientsParametersFrequency= namedtuple("GradientsParametersFrequency",["impedence_data","mutual_data","voltage_source_data","current_source_data"])
GradientsParametersTemporal = namedtuple("GradientsParametersTemporal",["coil_data","res_data","capa_data","inductive_mutual_data","res_mutual_data","voltage_source_data","current_source_data"])

def parallel_sum(*impedences):
    """Combine any number of impedance graphs in parallel.

    Parameters
    ----------
    *impedences : scipy.sparse.coo_array
        Sparse impedance matrices to combine.

    Returns
    -------
    scipy.sparse.coo_array
        Resulting impedance matrix.
    """
    coords_tot = np.concatenate([impedence.coords for impedence in impedences],axis=1)
    data_tot = np.concatenate([impedence.data for impedence in impedences])
    current_indexes = np.arange(0,data_tot.shape[0],dtype=int)

    uniques,indexes,inverse,counts = np.unique(coords_tot,return_index=True,return_inverse=True,return_counts=True,axis=1)
    new_coords = uniques
    new_data = data_tot[indexes].astype(complex)

    remaining_coords = coords_tot.copy()
    remaining_data = data_tot.copy()
    reverse_counts = counts[inverse]
    reverse_counts_ref = reverse_counts.copy()

    reverse_counts[indexes]=0
    reverse_indexes = indexes[inverse]


    while np.max(reverse_counts)>1:
        mask = (reverse_counts>1)
        remaining_coords = remaining_coords[:,mask]

        remaining_data = remaining_data[mask]
        current_indexes=current_indexes[mask]

        uniques,indexes,inverse,counts = np.unique(remaining_coords,return_index=True,return_inverse=True,return_counts=True,axis=1)
        new_data[reverse_indexes[current_indexes[indexes]]] = new_data[reverse_indexes[current_indexes[indexes]]]*remaining_data[indexes]/(new_data[reverse_indexes[current_indexes[indexes]]]+ remaining_data[indexes])
        reverse_counts = counts[inverse]
        reverse_counts[indexes]=0

    indexed_data = np.zeros(impedences[0].shape[0]**2,dtype=complex)
    indexed_data[new_coords[0]*impedences[0].shape[0]+new_coords[1]]=new_data
    return coo_array((new_data,(new_coords[0],new_coords[1])))


def serie_sum(*impedences):
    """Combine any number of impedance matrices in series.

    Parameters
    ----------
    *impedences : scipy.sparse.coo_array
        Sparse impedance matrices to combine.

    Returns
    -------
    scipy.sparse.coo_array
        Resulting impedance matrix.
    """
    return sum(impedences).tocoo()


def cast_complex_system_in_real_system(sys,b):
    """Convert an ``n``-dimensional complex system to a real system.

    The equivalent real system has dimension ``2n``. The original complex
    solution can be reconstructed as
    ``sol_real[:n] + 1.0j * sol_real[n:]``.

    Parameters
    ----------
    sys : scipy.sparse.coo_array, shape (n, n)
        System matrix with complex data.
    b : numpy.ndarray, shape (n,)
        Right-hand side with real or complex values.

    Returns
    -------
    sys_comp : scipy.sparse.coo_array, shape (2n, 2n)
        Real system equivalent to the complex system.
    new_b : numpy.ndarray, shape (2n,)
        Real right-hand side equivalent to the complex right-hand side.
    """
    coords = np.stack((sys.coords),axis=0)
    data = np.array(sys.data,dtype=complex)
    b= b.astype(complex)
    new_coords = np.concatenate((coords,coords+[[0],[sys.shape[0]]],coords+[[sys.shape[0]],[0]],coords+[[sys.shape[0]],[sys.shape[0]]]),axis=1)
    new_data = np.concatenate((data.real,-data.imag,data.imag,data.real),axis=0)
    sys_comp = coo_array((new_data,(new_coords[0],new_coords[1])))
    new_b = np.concatenate((b.real,b.imag),axis=0)
    return sys_comp,new_b


def constant_block_diag(A,repetitions):
    """Repeat a matrix along the diagonal.

    This is faster than a general block-diagonal construction when every block
    is identical.

    Parameters
    ----------
    A : scipy.sparse.coo_array, shape (n, n)
        Block to repeat along the diagonal.
    repetitions : int
        Number of repetitions.

    Returns
    -------
    scipy.sparse.coo_array, shape (repetitions * n, repetitions * n)
        Block-diagonal sparse matrix.
    """
    size = A.shape[0]
    indexes = A.data.shape[0]
    rows = np.tile(A.coords[0],(repetitions,))+size*np.repeat(np.arange(0,repetitions,dtype=int),indexes)
    cols = np.tile(A.coords[1],(repetitions,))+size*np.repeat(np.arange(0,repetitions,dtype=int),indexes)
    data = np.tile(A.data,(repetitions,))
    return coo_array((data,(rows,cols)),shape=(repetitions*size,repetitions*size))

def get_roots(all_coords, number_of_nodes=None):
    """Find the root of each node in a graph.

    Parameters
    ----------
    all_coords : numpy.ndarray, shape (2, n_edges)
        Node indices for each graph edge.
    number_of_nodes : int, optional
        Total number of nodes in the graph. Defaults to ``max(all_coords) + 1``.

    Returns
    -------
    roots : numpy.ndarray, shape (number_of_nodes,)
        Root of each node: the lowest node index of its connected component.
    """
    if number_of_nodes is None:
        number_of_nodes = int(np.max(all_coords))+1
    number_of_edges = all_coords.shape[1]
    graph = coo_array((np.ones(number_of_edges,dtype=np.int8),(all_coords[0],all_coords[1])),
                       shape=(number_of_nodes,number_of_nodes))
    _, labels = connected_components(graph,directed=False)
    # Labels are assigned in node order, so the first occurrence is the lowest index.
    _, first = np.unique(labels,return_index=True)
    return first[labels]

def compute_graph_components(all_coords,number_of_nodes=None):
    """Compute graph components from edge coordinates.
    It is a simple wrapper around :func:`get_roots` to group nodes by their connected components.

    Parameters
    ----------
    all_coords : numpy.ndarray, shape (2, n_edges)
        Node indices for each graph edge.
    number_of_nodes : int, optional
        Total number of nodes in the graph. Defaults to ``max(all_coords) + 1``.

    Returns
    -------
    list of numpy.ndarray
        Node indices in each connected component.
    """
    if number_of_nodes is None:
        number_of_nodes = int(np.max(all_coords))+1
    roots = get_roots(all_coords,number_of_nodes)
    return [np.arange(0,number_of_nodes,dtype=int)[roots==i] for i in np.unique(roots)]




def build_big_temporal_system(S1,S2,dt,rhs,sol,nb_timesteps):
    """Build a temporal system over multiple time steps.

    The solution concatenates all time steps except the initial one. Reshaping
    it to ``(nb_timesteps, sol.shape[0])`` produces an array indexed by time
    step.

    Parameters
    ----------
    S1 : scipy.sparse.coo_array, shape (n, n)
        Real part of the temporal system.
    S2 : scipy.sparse.coo_array, shape (n, n)
        Derivative part of the temporal system.
    dt : float
        Simulation time step.
    rhs : numpy.ndarray, shape (n,)
        Right-hand side of the system.
    sol : numpy.ndarray, shape (n,)
        Initial-condition solution.
    nb_timesteps : int
        Number of time steps.

    Returns
    -------
    S : scipy.sparse.coo_array, shape (nb_timesteps * n, nb_timesteps * n)
        Left-hand side of the expanded temporal system.
    RHS : numpy.ndarray, shape (nb_timesteps * n,)
        Right-hand side of the expanded temporal system.
    """
    A = constant_block_diag((S2+dt*S1).tocoo(),nb_timesteps)
    B = constant_block_diag(-S2,nb_timesteps-1)
    B = coo_array((B.data,(B.coords[0]+S1.shape[0],B.coords[1])),shape=A.shape)
    S = A+B
    RHS = np.concatenate([rhs*dt+S2@sol]+[rhs*dt]*(nb_timesteps-1),axis=0)
    return S,RHS


