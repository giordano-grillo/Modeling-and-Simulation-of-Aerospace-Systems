# Modeling and Simulation of Aerospace Systems
 
Two individual assignments from the course *Modeling and Simulation of Aerospace Systems* (M.Sc. Space Engineering, Politecnico di Milano, A.Y. 2022/23). The first assignment implements numerical methods for nonlinear equations and ordinary differential equations from scratch and studies their accuracy, cost and stability. The second applies lumped-parameter modeling to mechanical, electrical, thermal and hydraulic systems, then identifies unknown parameters from measured data.
 
Everything is written in plain MATLAB. The integrators of Assignment 1 are implemented by hand; Assignment 2 uses the built-in `ode` solvers, chosen on the basis of each system's eigenvalues.
 
**Author:** Giordano Grillo
 
## Repository structure
 
```
assignment1_numerical_methods/
    numerical_methods.m        root finding, Runge-Kutta, stability regions, stiff and multistep methods
assignment2_physical_modeling/
    physical_modeling.m        five multi-domain models with simulation and parameter identification
    data/README.md             course-provided measurement files used by Ex. 1 and Ex. 4
docs/                          submitted reports (19 and 35 pages)
results/                       figures used in this README
```
 
## How to run
 
Open either script in MATLAB and run it whole, or run one `%% Ex` section at a time; each section clears the workspace and produces its own figures. Both scripts need MATLAB R2018b or later, because their functions are defined locally at the end of the file and Assignment 1 plots with `xline` and `yline`. Assignment 2 also needs the Optimization Toolbox (`fmincon`), and its Ex. 1 and Ex. 4 read two measurement files that must be placed in `assignment2_physical_modeling/data/` first.
 
## Assignment 1: numerical methods
 
| Ex. | Problem | Main result |
|---|---|---|
| 1 | Zero of f(x) = sin x + x − 1 with bisection, secant and regula falsi, to 8 digits | x = 0.51097343; the secant method needs 8 function evaluations, regula falsi 10, bisection 32 |
| 2 | Zeros of a 2-D vector function with Newton's method, analytical vs centred finite-difference Jacobian | Roots (1.9027, 1.3794) and (2.5696, −1.6030) in 5 iterations; the analytical Jacobian ends with a slightly smaller step error |
| 3 | Heun (RK2) and RK4 on a scalar IVP with known solution, for steps from 0.5 to 0.01 | Error against CPU time shows that RK4 with a larger step beats RK2 with a smaller one |
| 4 | Stability regions of RK2 and RK4 from the one-step operator F(h, α) | Largest stable step on the negative real axis: 2.0000 (RK2) and 2.7853 (RK4) |
| 5 | Step size that meets a given accuracy (10⁻³ to 10⁻⁶) for RK1, RK2 and RK4, over all α | Higher order allows much larger steps, so RK4 needs the fewest function evaluations at every tolerance |
| 6 | Stability domains of the back-interpolation method BI2θ for θ from 0.1 to 0.9 | For θ < 0.5 the implicit part dominates and the whole left half-plane is stable |
| 7 | Stiff linear IVP with eigenvalues −1 and −400, solved with RK4 and IEX4 at h = 0.1 | RK4 diverges because hλ = −40 lies far outside its region; IEX4 keeps the error near 10⁻⁷ |
| 8 | Nonlinear 2-D IVP with AB3, AM3, ABM3 and BDF3 at h = 0.1 | AB3 becomes unstable after about 0.2 s and ABM3 loses accuracy between 0.8 and 2.3 s, while AM3 and BDF3 follow the solution throughout |
 
<table>
<tr>
<td><img src="results/a1_stability_regions_rk2_rk4.png" alt="Stability regions of RK2 and RK4"></td>
<td><img src="results/a1_stability_regions_bi2theta.png" alt="Stability domains of BI2 theta"></td>
</tr>
<tr>
<td align="center">Stability regions of RK2 and RK4, with the eigenvalues of the Ex. 3 problem (Ex. 4)</td>
<td align="center">Stability boundaries of BI2θ for five values of θ (Ex. 6)</td>
</tr>
<tr>
<td><img src="results/a1_stiff_problem_rk4_iex4.png" alt="Stiff problem eigenvalues against RK4 and IEX4 regions"></td>
<td><img src="results/a1_stiff_problem_errors.png" alt="RK4 and IEX4 errors on the stiff problem"></td>
</tr>
<tr>
<td align="center">Eigenvalues of the stiff problem against the RK4 and IEX4 regions (Ex. 7)</td>
<td align="center">Resulting errors: RK4 grows without bound, IEX4 stays near 10⁻⁷ (Ex. 7)</td>
</tr>
</table>
 
<p align="center"><img src="results/a1_error_vs_cpu_time.png" width="48%" alt="Integration error against CPU time for Heun and RK4"><br>Integration error against CPU time for Heun and RK4 (Ex. 3)</p>
 
## Assignment 2: physical modeling
 
The report opens with short answers on the stages of a dynamic investigation, the usual modeling assumptions, and the effort and flow variables shared by the different physical domains. The five exercises follow.
 
| Ex. | System | Model and method | Main result |
|---|---|---|---|
| 1 | Miniaturized reaction wheel: two disks joined by a flexible shaft, with a nonlinear damper | Fourth-order ODE solved with `ode45`; shaft stiffness and damper coefficient fitted to noisy accelerometer samples with `fmincon` | k = 3.14 N·m/rad and b = 2.72, with residuals of order 10⁻³ rad/s² |
| 2 | RLC circuit with a current-dependent resistor | Second-order nonlinear ODE in the capacitor voltage, solved with `ode113`, both unforced and driven by v(t) = sin(ωt)·atan(t) | Capacitor voltage histories for both cases |
| 3 | Multilayer rocket-nozzle wall (Inconel 718 lining, graphite conductor, interface, cork insulator, AISI 347 coating) | Thermal networks with one node and with two nodes per capacitive layer, solved with `ode45` while the inner wall rises from 20 °C to 1000 °C in 1 s | The graphite reaches the inner-wall temperature within a minute, while the cork carries almost all of the drop across the wall |
| 4 | DC motor driving two disks through a flexible, damped shaft | Five-state linear model; eigenvalues from −10⁵ to 0 make it stiff, so `ode15s` is used; motor constant and resistance fitted to a measured speed profile | K<sub>m</sub> = 16.67 and R = 227.1 Ω reproduce the measured profile |
| 5 | Thermo-hydraulic loop: tank, axial-piston pump with a pressure-compensating pilot piston, check valve, distributor, leaking filter and a heat exchanger with a three-layer wall | Pressures from distributed and concentrated losses, a Rayleigh-flow drop across the exchanger, and lumped wall temperatures; eigenvalues −0.25 ± 22.6i, −0.71 and −0.003, so `ode15s` | Pressures, flow rates and temperatures over 25 s; a proportional cooler is proposed and simulated to hold the fluid near 20 °C |
 
<table>
<tr>
<td><img src="results/a2_nozzle_thermal_network.png" alt="Two-node thermal network of the nozzle wall"></td>
<td><img src="results/a2_nozzle_temperatures_two_nodes.png" alt="Nozzle wall temperatures with the two-node model"></td>
</tr>
<tr>
<td align="center">Node placement and equivalent circuit of the two-node nozzle model (Ex. 3)</td>
<td align="center">Temperatures across the wall with the two-node model (Ex. 3)</td>
</tr>
<tr>
<td><img src="results/a2_nozzle_temperature_field.png" alt="Temperature through the wall thickness over time"></td>
<td><img src="results/a2_electromechanical_identification.png" alt="Computed and measured angular velocity of the second disk"></td>
</tr>
<tr>
<td align="center">Temperature through the wall thickness over time (Ex. 3)</td>
<td align="center">Computed and measured speed of the second disk after identification (Ex. 4)</td>
</tr>
<tr>
<td><img src="results/a2_disk_identification.png" alt="Disk accelerations with the identified parameters"></td>
<td><img src="results/a2_hydraulic_temperatures.png" alt="Heat exchanger and fluid temperatures"></td>
</tr>
<tr>
<td align="center">Disk accelerations with the identified stiffness and damping (Ex. 1)</td>
<td align="center">Heat-exchanger wall and fluid temperatures under the oscillating external load (Ex. 5)</td>
</tr>
</table>
 
<p align="center"><img src="results/a2_heat_exchanger_wall.png" width="70%" alt="Lumped model of the heat exchanger wall"><br>Lumped model of the three-layer heat-exchanger wall (Ex. 5)</p>
 
## Changes from the submitted version
 
The code is the submitted code, with four small corrections and the data paths made relative to the script.
 
- **Assignment 1, Ex. 8:** the eigenvalue of the y-equation is now 1 − x(t), as derived in the report; the script had used 1 minus the eigenvalue of the x-equation. Only the eigenvalue plot changes, and the curve stays in the right half-plane, so the discussion holds.
- **Assignment 2, Ex. 2:** in the driven circuit the voltage across the nonlinear resistor carried an extra factor R₁/L. The corrected model differs from the original by at most 0.01 V on a signal of about 1 V.
- **Assignment 2, Ex. 4:** the matrix used only to compute the eigenvalues had the motor torque term with the wrong sign, while the simulation itself was correct. The eigenvalues become −1.0·10⁵, −3.95, 0 and −0.29 ± 1.27i; the report lists the values from the old matrix, which include a spurious positive eigenvalue. The system is still stiff, so the choice of `ode15s` is unchanged.
- **Assignment 2, Ex. 5:** the wall-to-fluid coupling term in the same kind of eigenvalue matrix had the wrong sign. The eigenvalues are unchanged to four digits.
 
The figures in `results/` and the reports in `docs/` come from the submitted version.
