# Experimental Features



ElecSolver provides an init system feature that allows users to obtain the initial condition of the electric system when the simulation starts.

This feature is essential when assessing the system's response to a threshold input signal. However, some configurations prevent the circuit from responding to a threshold input:

- A voltage source with capacitance connected to its terminals.
- Inductances that, if disconnected from the circuit, split the current source terminals from one another

In these cases, the init system is not defined, and the system can only respond to differentiable inputs.

When these conditions are not met, the system can respond to a threshold input, and you may use the initial-condition system to obtain a suitable starting point for the simulation.

## About the init system

When the circuit allows a threshold input, you may use the initial-condition system to obtain the starting point for the simulation.
```python
# After the system is built
S_i, b = elec_sys.get_init_system()
# Solve the initial-condition system for the starting point of the simulation
sol = spsolve(S_i.tocsr(), b)
```
However, this feature does not always work:

- It fails when there are two capacitances in parallel in the system.
- It fails when an inductance is connected to a dead end in the circuit.
- It fails when multiple inductances are connected in series.

To circumvent these limitations, we provide a robust init system that can handle these special cases more effectively. If the standard init system fails, the robust init system can be used as an alternative.

## About the robust init system

The robust init system does not provide a physical solution at $t=0+$ in the same sense as the standard init system. Instead, it offers a mathematically consistent initial condition that allows the simulation to run even in cases where the standard init system would fail. It relies on the fact that currents in capacitors and potentials in terminals of lonely inductances are algebraic unknowns.

It is important to note that while the robust init system increases the range of circuits that can be simulated, a user should not rely on its solution as a substitute for the physically accurate initial conditions provided by the standard init system.

In short, **do not use the result of the robust init system as the first time-step solution in your simulation**. Try to use the standard init system whenever possible, as it is more physically sound.

You can use it very similarly to the standard init system by calling `get_robust_init_system()` after building the system:

```python
S_i_robust,b = elec_sys.get_robust_init_system()
sol = spsolve(S_i_robust.tocsr(),b)
```

We are still trying to unify both solutions into a single coherent framework that can handle a wider range of initial conditions while maintaining physical accuracy.


## Example Usage
```python
## Simple tetrahedron
res_coords  = np.array([[1],[2]],dtype=int)
res_data = np.array([1],dtype=float)
## previous init system could not handle coils connecting a single node
coil_coords  = np.array([[],[]],dtype=int)
coil_data = np.array([],dtype=float)
## previous init system could not handle 2 capacitors connected to the same node
capa_coords = np.array([[0],[1]],dtype=int)
capa_data = np.array([1],dtype=float)

## total impedance
mutual_coords=np.array([[],[]],dtype=int)
mutual_data = np.array([],dtype=float)


res_mutual_coords=np.array([[],[]],dtype=int)
res_mutual_data = np.array([],dtype=float)

elec_sys = TemporalSystemBuilder(coil_coords,coil_data,res_coords,res_data,capa_coords,capa_data,mutual_coords,mutual_data,res_mutual_coords,res_mutual_data)
elec_sys.add_voltage_source(10,0,2)
elec_sys.set_ground(0)
elec_sys.build_system()
S_i_robust,b = elec_sys.get_robust_init_system()
sol = spsolve(S_i_robust.tocsr(),b)
S_i, rhs = elec_sys.get_init_system()
sol_init = spsolve(S_i.tocsr(),rhs)
print("The two init system solutions are different")
print("Robust init system solution:",sol)
print("Standard init system solution:",sol_init)
S1,S2,b = elec_sys.get_system()
dt = 0.1
print("Solving first timestep of the system with both init system solutions provide the same solution")
np.testing.assert_allclose(spsolve(S2+dt*S1,b*dt+S2@sol), spsolve(S2+dt*S1,b*dt+S2@sol_init))
```
