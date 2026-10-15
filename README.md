# Analytical_Mechanics_Numerical_Methods_Projects
![tests](https://github.com/arredondojullianjoseph/Analytical_Mechanics_Numerical_Methods_Projects/actions/workflows/tests.yml/badge.svg)
## Project 1: Vertical Loop Motion Solver

Solves the motion of a bead locked to a vertical circular wire of radius $R$ with a constant propulsive force, linear drag, and friction proportional to $|F_N|$. The bead cannot leave the wire. The script animates the default parameters, plots position, speed, acceleration, and the generalized forces against time, then finds the largest g-force the bead reaches once its speed stops growing loop to loop in the critical case.

![Bead on the vertical loop](project_1/circular_motion.gif)

### Mathematical model

Derivation of the equation of motion:

[Derivation, page 1](project_1/derivation_pg1.png)

[Derivation, page 2](project_1/derivation_pg2.png)

**Note:** page 2 has three inconsistencies with the code. $mR^2\ddot{\theta}$ should have a plus ($+$) $mg\cos\theta$ term rather than a minus ($-$) term. The scan writes $F_N = |mR\dot{\theta}^2 + mg\cos\theta|$, but this document and the code use a signed $F_N$ and apply the absolute value only in the friction term. The scan also names the drag constant $c$, while the code names it $k$.

$\theta$ is measured from the bottom of the loop. 

$$F_N = m\left(R\dot{\theta}^2 + g\cos\theta\right)$$

$$\ddot{\theta} = \frac{F_p}{mR} - \frac{g}{R}\sin\theta - \frac{k}{m}\dot{\theta} - \mu\left|\dot{\theta}^2 + \frac{g}{R}\cos\theta\right| \mathrm{sgn}(\dot{\theta})$$

$F_N$ is the inward normal. Friction uses $|F_N|$ because the bead stays on the wire even if $F_N$ would change sign; a coaster would have left the track at $F_N = 0$. Generalized forces are the tangential forces times $R$ (N·m).

g-force is $F_N/(mg)$.

### Implementation

- **Solver:** `solve_ivp` integrates $[\dot{\theta}, \ddot{\theta}]$. $\mathrm{sgn}(\dot{\theta})$ is smoothed to $\tanh(\dot{\theta}/\epsilon)$ so the solver doesn't stall each time $\dot{\theta}$ crosses zero.
- **Time scale:** time windows are in units of $\tau = \sqrt{R/g}$, so that they can work for any loop size.
- **Critical force:** the bead starts from rest at the left vertical section ($\theta = -\pi/2$). `brentq` finds the $F_p$ where the smallest $F_N$ over the top half of the first loop is exactly zero (the grazing-coaster diagnostic).
- **Events:** each first-loop run stops when the bead clears the top half or stalls.
- **Asymptotic g-force:** each lap is $+2\pi$ in $\theta$ from the left vertical. Peak $F_N/(mg)$ is compared lap to lap; when consecutive laps agree, that peak is the reported g-force. The run is capped at $1000\tau$.
- **Figures:** GIF and plots use the default parameters ($F_p = 10$ N, rest at the bottom) with the same $10^{-8}$ relative and absolute tolerances as the other solves. The critical-force search runs after that.
- **Automated tests:** `project_1/test_1.py` checks the model against physics that can be worked out by hand, using pytest. The frictionless $F_{p,\mathrm{crit}}$ check is the one comparison of the full pipeline against an independent closed-form result.

### Results

Defaults: $m = 1.0$ kg, $R = 0.50$ m, $g = 9.81$ m/s², $k = 0.20$ kg/s, $\mu = 0.10$, $F_p = 10$ N, starting from rest at the bottom. Those values are used to animate the motion and to plot position vs time, speed vs time, acceleration vs time, and all generalized forces (separately) vs time.

#### Max asymptotic g-force

A separate scenario starts from rest at a vertical section of track and makes it over the top of the loop with a normal force of zero the first time around, so that if it wasn't locked to the track like a rollercoaster, it would make it around the loop without losing contact.

Given those same conditions and being allowed to continue with the same propulsive force, the largest g-force the vehicle attains once in an asymptotic condition where loop by loop it is no longer gaining speed is 7.93 g.

| Quantity | Value |
| --- | --- |
| $F_{p,\mathrm{crit}}$ | 5.886 N ($0.600\,mg$) |
| Largest g-force once loop by loop it is no longer gaining speed | 7.93 g |

#### Kinematics

Position vs time, speed vs time, and acceleration vs time (tangential $R\ddot{\theta}$ and centripetal $R\dot{\theta}^2$).

![Position, speed, and acceleration vs time](project_1/kinematics.png)

#### Generalized forces

All generalized forces separately vs time: propulsion, gravity, linear drag, and friction, each as $Q_\theta$ in N·m.

![Generalized forces vs time](project_1/forces.png)

### Verification

`project_1/test_1.py` runs six checks:

| Test | Checks |
| --- | --- |
| Normal force at the top | $F_N = 0$ when $R\dot{\theta}^2 = g$ at $\theta = \pi$. |
| Work-energy | The change in mechanical energy equals the work done by propulsion, drag, and friction, to 1 part in $10^5$ |
| Asymptotic convergence | Consecutive laps have the same peak g-force, so speed has stopped growing loop to loop |
| First-loop grazing | At $F_{p,\mathrm{crit}}$, the smallest $F_N$ on the top half of the first loop is zero and not negative |
| Frictionless critical force | With $k = \mu = 0$, $F_{p,\mathrm{crit}}/(mg) = 0.325850$ |
| Lap events | Each `completed_lap` event is $+2\pi$ in $\theta$ |

### Limitations

- The object is a point mass locked to the wire. $F_N < 0$ is allowed by the constraint; it is only used as a diagnostic when finding $F_{p,\mathrm{crit}}$.
- Friction has no static component.
- With $k = 0$ and $\mu = 0$ there is no asymptotic state, and the script raises an error.
- The critical propulsion scales as $F_{p,\mathrm{crit}} = mg \cdot f(\mu, k\sqrt{R/g}/m)$. $R$ enters only through the drag term, so with $k = 0$ the critical force is independent of $R$. Increasing $m$ raises $mg$ but also lowers the dimensionless drag, so the net effect on $F_{p,\mathrm{crit}}$ is not obvious.
- The consecutive-lap stop at a $10^{-4}$ relative difference assumes the peak still shrinks by a substantial factor each lap. With these parameters the difference shrinks by about 4× per lap, so the leftover error is about a third of the last difference. With lighter damping that ratio approaches 1, and the same criterion can stop before the peak has settled.

### Usage

Requires `numpy`, `scipy`, `matplotlib`, `pillow`, and `pytest`.

```bash
cd project_1
python Project_1.py
```

Prints $F_{p,\mathrm{crit}}$ and `max g-force` for the critical case and saves `circular_motion.gif`, `kinematics.png`, and `forces.png` from the default run in `project_1/`.

### Running tests

From the repository root:

```bash
pytest -v
```
