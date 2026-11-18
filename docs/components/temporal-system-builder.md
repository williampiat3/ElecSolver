# TemporalSystemBuilder

This class models **time-dependent** systems using resistors, capacitors, coils, and mutuals. Unlike the `FrequencySystemBuilder`, it explicitly separates the order 0 and derivative parts of the system. Given the resistive, capacitive, and inductive components, it constructs the corresponding linear system ($S_1$, $S_2$, rhs) for time evolution:

$$
S_2\dot{x} + S_1x = \mathrm{rhs}
$$

The system is subject to the initial condition $x(0) = x_0$.

The initial condition can be computed by solving the initial-condition system $S_i x_0 = b$ if the system allows it. See [Experimental Features](../experimental-features.md) for more details. Otherwise, you will need to provide it yourself.

You may then use the integration scheme of your choice to simulate the system's time evolution.
In all examples provided in the tests we use, for simplicity and stability, the implicit Euler scheme for time integration:

$$
(S_2 + dt S_1) x_{n+1} = S_2 x_n + dt \mathrm{rhs}
$$

Note that the user is free to choose any integration scheme that suits their needs.

!!! note
    Should you need to make an AC sweep study the `TemporalSystemBuilder` is well-suited since it splits the system into the derivative ($S_2$) and algebraic part ($S_1$) explicitly. You may directly make the study on $S(\omega) = S_1 + j\omega S_2$ for different frequencies $\omega$ without having to reconstruct the system for each frequency (as the `FrequencySystemBuilder` would require).

## Features

- Supports voltage and current sources
- Models inductive and resistive mutuals
- Detects and couples multiple subsystems
- Accepts resistors, capacitors, and inductors
- Constructs sparse linear systems in COO format

## Example

We would like to study the following system:

![Temporal system](../img/schema2.png)

With `R=1`, `L=0.1`, and `C=2`, this gives:

``` py
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse.linalg import spsolve
from ElecSolver import TemporalSystemBuilder

## Define resistors
res_coords = np.array([[0, 2], [1, 3]], dtype=int)
res_data = np.array([1, 1], dtype=float)

## Define inductors
coil_coords = np.array([[1, 0], [3, 2]], dtype=int)
coil_data = np.array([0.1, 0.1], dtype=float)

## Define capacitors
capa_coords = np.array([[1, 3], [2, 0]], dtype=int)
capa_data = np.array([2, 2], dtype=float)

## Define empty mutuals
mutuals_coords = np.array([[], []], dtype=int)
mutuals_data = np.array([], dtype=float)

res_mutuals_coords = np.array([[], []], dtype=int)
res_mutuals_data = np.array([], dtype=float)

## Initialize the system
elec_sys = TemporalSystemBuilder(
    coil_coords,
    coil_data,
    res_coords,
    res_data,
    capa_coords,
    capa_data,
    mutuals_coords,
    mutuals_data,
    res_mutuals_coords,
    res_mutuals_data,
)

## Add source
elec_sys.add_current_source(10, 1, 0)

## Setting ground at point 0
elec_sys.set_ground(0)

## Build system
elec_sys.build_system()

# Get the initial-condition system
S_i, b = elec_sys.get_init_system()
sol = spsolve(S_i.tocsr(), b)

# Get system (S1 is real part, S2 derivative part)
S1, S2, rhs = elec_sys.get_system()

## Solve using the implicit Euler scheme
dt = 0.08
vals_res1 = []
vals_res2 = []

for _ in range(50):
    temporal_response = elec_sys.build_intensity_and_voltage_from_vector(sol)
    vals_res1.append(temporal_response.intensities_res[1])
    vals_res2.append(temporal_response.intensities_res[0])
    sol = spsolve(S2 + dt * S1, b * dt + S2 @ sol)

plt.xlabel("Time")
plt.ylabel("Intensity")
plt.plot(vals_res1, label="intensity res 1")
plt.plot(vals_res2, label="intensity res 2")
plt.legend()
plt.savefig("intensities_res.png")
```

This outputs the following graph, which displays the current passing through the resistors:

![Intensity through resistances](../img/intensities_res.png)

## Gradient Backpropagation

`TemporalSystemBuilder` can backpropagate gradients from `S_init`, `S1`, `S2`, and `rhs` to component parameters.

This makes it possible to optimize circuit parameters with gradient descent in loops where the solver output is compared to a target.

### Example: Optimize Capacitor Values

In this example, we optimize `capa_data` so the solution at `t=0.8` matches a target response.

``` py
import numpy as np
from scipy.sparse.linalg import spsolve
from ElecSolver import TemporalSystemBuilder

## Simple tetrahedron
res_coords = np.array([[0, 2], [1, 3]], dtype=int)
res_data = np.array([1, 1], dtype=float)

coil_coords = np.array([[1, 0], [2, 3]], dtype=int)
coil_data = np.array([1, 1], dtype=float)

capa_coords = np.array([[1, 2], [3, 0]], dtype=int)
capa_data = np.array([1, 1], dtype=float)

## Mutuals
mutuals_coords = np.array([[], []], dtype=int)
mutuals_data = np.array([], dtype=float)

res_mutuals_coords = np.array([[], []], dtype=int)
res_mutuals_data = np.array([], dtype=float)

elec_sys = TemporalSystemBuilder(
    coil_coords,
    coil_data,
    res_coords,
    res_data,
    capa_coords,
    capa_data,
    mutuals_coords,
    mutuals_data,
    res_mutuals_coords,
    res_mutuals_data,
)
elec_sys.add_current_source(10, 1, 0)
elec_sys.set_ground(0)
elec_sys.build_system()

## Get the initial-condition system
S_i, rhs = elec_sys.get_init_system(sparse_rhs=True)
## Get the temporal systems
S1, S2, rhs = elec_sys.get_system(sparse_rhs=True)
## Solve the initial-condition system
sol_init = spsolve(S_i.tocsr(), rhs.todense())

## Time iteration with the implicit Euler scheme for one time step
dt = 0.8
B = rhs * dt + S2 @ sol_init
A = S2 + dt * S1
sol = spsolve(A, B)

# Target solution (artificially made by setting capa_data = np.array([0.1, 1], dtype=float))
sol_target = np.array([
    3.24786325,
    -1.1965812,
    -6.16809117,
    0.61253561,
    0.58404558,
    -2.63532764,
    0.0,
    6.16809117,
    2.10826211,
    1.4957265,
])

for _ in range(1000):
    ## Compute gradients
    dB = 2 * spsolve(A.T, sol - sol_target)
    ## Apply the chain rule for capa_data gradients (S2 appears twice in the computation graph)
    dS2 = -(dB[S2.row] * sol[S2.col]) ## Gradient from the solver (A\B) to S2
    dS2 += dB[S2.row] * sol_init[S2.col] ## Gradient from the solver (A\B) to S2 through B

    ## Backpropagate gradients from dS2 to capa_data
    gradients = elec_sys.backpropagate_gradients(dS2=dS2)
    ## Change capa_data using gradient descent
    elec_sys.capa_data = elec_sys.capa_data - 0.01 * gradients.capa_data

    ## After updating capa_data, rebuild the system to update S1, S2 and rhs
    elec_sys.build_system()
    S1, S2, rhs = elec_sys.get_system(sparse_rhs=True)
    ## Recompute the solution with the implicit Euler scheme
    B = rhs * dt + S2 @ sol_init
    A = S2 + dt * S1
    sol = spsolve(A, B)

## Check whether we converged to the correct solution
np.testing.assert_allclose(elec_sys.capa_data, np.array([0.1, 1], dtype=float))
```

For additional backpropagation examples, see `tests/test_gradients.py`.

!!! note

    Although ElecSolver provides backpropagation, it does not provide an automatic differentiation mechanism. You may wrap ElecSolver in automatic differentiation libraries, such as `autograd`, `jax`, and `PyTorch`, to avoid computing gradients manually.
