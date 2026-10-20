"""
Simulate a bead locked to a vertical circular wire of radius R.

Includes a constant propulsive force, linear drag, and friction proportional
to |F_N|. The bead cannot leave the wire, so the constraint and the |F_N|
friction law stay in force even if a coaster would have lost contact.

Running this file animates the default parameters, then finds the critical
propulsion at which the inward normal first hits zero on the opening loop
(the grazing-coaster diagnostic) and reports that angle and the asymptotic
peak g-force.
"""

from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# System parameters
m, r, g, k, mu = 1.0, 0.50, 9.81, 0.20, 0.10
f_p = 10
tau = np.sqrt(r/g)       # Characteristic time scale
eps = 1e-3/tau           # Small parameter to smooth the friction sign function

def dSdt(t, S, f_p=f_p):
    """
    Compute the state derivatives for the ODE solver.
    """
    theta, omega = S
  
    # Angular acceleration. 
    alpha = (f_p / (m*r) - (g/r)*np.sin(theta) - (k/m)*omega 
             - np.abs(mu*(omega**2 + (g/r)*np.cos(theta)))*np.tanh(omega/eps)) #np.tanh(omega/eps) smoothly approximates np.sign(omega)
    return [omega, alpha]

def normal_force(theta, omega):
    """Inward normal force of the wire on the bead."""
    return m*(r*omega**2 + g*np.cos(theta))

# 4. Find a scenario where the object starts from rest at a vertical
#    section of track and makes it over the top of the loop with a
#    normal force of zero the first time around so that if it wasn't
#    locked to the track like a rollercoaster, that it would make it
#    around the loop without losing contact.
def passed_top(t, S, f_p):
    """triggered when the bead successfully makes it over the top."""
    return S[0] - 1.5*np.pi
passed_top.terminal = True
passed_top.direction = 1

def stalled(t, S, f_p):
    """triggered if the bead falls back or stalls."""
    return S[1] - 10*eps
stalled.terminal = True
stalled.direction = -1

def first_loop_top_half(f_p):
    """
    theta, omega on the top half of the first loop.
    Returns None if the bead stalls before clearing the top.
    """
    # Start at rest on the left vertical section of the wire (theta = -pi/2)
    run = solve_ivp(dSdt, [0, 100*tau], [-np.pi/2, 0.0], args=(f_p,), events=[passed_top, stalled],
                    dense_output=True, rtol=1e-8, atol=1e-8)

    if run.t_events[0].size == 0:
        return None

    theta_run, omega_run = run.sol(np.linspace(0, run.t_events[0][0], 1001))
    on_top = theta_run >= np.pi/2
    return theta_run[on_top], omega_run[on_top]


def lowest_normal_force(f_p):
    """
    Run simulation to see if the bead makes the loop.
    Returns the minimum inward normal force over the top half of the first loop.
    """
    top = first_loop_top_half(f_p)
    if top is None:
        return -np.inf
    return normal_force(*top).min()


def grazing_angle(f_p):
    """
    Angle from the bottom where F_N is smallest on the top half of the first loop.
    """
    top = first_loop_top_half(f_p)
    if top is None:
        raise ValueError("bead did not clear the loop")
    theta, omega = top
    return theta[normal_force(theta, omega).argmin()]


def critical_propulsion():
    """
    Return F_p,crit: propulsion at which min F_N over the top half of the first
    loop is zero, starting from rest at the left vertical.
    """
    # Bracket the root by doubling f_p until the bead clears the loop with a positive normal force
    f_p_high = m*g
    while lowest_normal_force(f_p_high) < 0:
        f_p_high *= 2

    # Find the exact f_p where the minimum normal force is exactly 0
    return brentq(lowest_normal_force, 0.0, f_p_high)

# Given those same conditions and being allowed to continue with the
# same propulsive force, what is the largest g-force the vehicle will
# attain once in an asymptotic condition where loop by loop it is no
# longer gaining speed?
def completed_lap(t, S, f_p):
    """Zero at every crossing of the left vertical; forward_laps decides which crossings are laps."""
    return np.sin((S[0] + np.pi/2) / 2)

def forward_laps(run):
    """First time the bead reaches each lap boundary theta = -pi/2 + 2*pi*n, n >= 1."""
    n, first = np.unique(np.rint((run.y_events[0][:, 0] + np.pi/2) / (2*np.pi)), return_index=True)
    first = first[n >= 1]
    return run.t_events[0][first], run.y_events[0][first]

def asymptotic_g_force(f_p):
    """Peak F_N/(m g) on each lap until consecutive laps agree."""
    if k == 0 and mu == 0:
        raise ValueError("no dissipation: speed grows forever, so there is no asymptotic g-force")

    run = solve_ivp(dSdt, [0, 1000*tau], [-np.pi/2, 0.0], args=(f_p,),
                    events=completed_lap, dense_output=True, rtol=1e-8, atol=1e-8)
    times = np.concatenate(([0.0], forward_laps(run)[0]))
    peaks = []
    for t0, t1 in zip(times[:-1], times[1:]):
        peak = normal_force(*run.sol(np.linspace(t0, t1, 1001))).max() / (m*g)
        peaks.append(peak)
        if len(peaks) >= 2 and abs(peaks[-1] - peaks[-2]) < 1e-7*peaks[-1]:
            return peaks
    raise ValueError("laps never settled")

if __name__ == "__main__":
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation

    out_dir = Path(__file__).resolve().parent

    # Default run: f_p = 10 N, rest at the bottom
    t_eval = np.linspace(0, 50*tau, 1001)
    theta0, omega0 = 0.0, 0.0
    sol = solve_ivp(dSdt, [t_eval[0], t_eval[-1]], [theta0, omega0], t_eval=t_eval,
                    dense_output=True, rtol=1e-8, atol=1e-8)
    theta, omega = sol.y
    x, y = r*np.sin(theta), -r*np.cos(theta) # Convert polar/angular coordinates to Cartesian

    # 1. Make an animation of the motion
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.set_xlim(-1.3*r, 1.3*r)
    ax.set_ylim(-1.3*r, 1.3*r)
    ax.set_aspect("equal")
    ax.add_patch(plt.Circle((0, 0), r, fill=False, linestyle="--", color="gray"))
    ball, = ax.plot([], [], "o", color="tab:red", markersize=10)

    # GIF frame delays are whole hundredths of a second, so 25 fps (4/100 s per frame) plays in real time.
    fps = 25
    theta_anim = sol.sol(np.arange(0, t_eval[-1], 1/fps))[0]
    x_anim, y_anim = r*np.sin(theta_anim), -r*np.cos(theta_anim)

    def draw_frame(frame):
        """Update function for the animation."""
        ball.set_data([x_anim[frame]], [y_anim[frame]])
        return ball,

    ani = animation.FuncAnimation(fig, draw_frame, frames=len(theta_anim), interval=1000/fps, blit=True)
    ani.save(out_dir / "circular_motion.gif", writer=animation.PillowWriter(fps=fps))

    # 2. Make plots of position vs time, speed vs time, and acceleration vs time
    v = r*omega
    a_t = r*dSdt(sol.t, sol.y)[1]
    a_n = r*omega**2

    fig, axes = plt.subplots(3, 1, figsize=(7, 8), sharex=True)
    axes[0].plot(sol.t, x, label="x")
    axes[0].plot(sol.t, y, label="y")
    axes[0].set_ylabel("position (m)")
    axes[0].legend()
    axes[1].plot(sol.t, v)
    axes[1].set_ylabel("speed v (m/s)")
    axes[2].plot(sol.t, a_t, label="tangential")
    axes[2].plot(sol.t, a_n, label="centripetal")
    axes[2].set_ylabel("acceleration (m/s^2)")
    axes[2].legend()
    axes[2].set_xlabel("t (s)")
    fig.tight_layout()
    fig.savefig(out_dir / "kinematics.png", dpi=150)

    # 3. Make plots of all generalized forces (separately) vs time
    Q = r * np.array([
        np.full_like(sol.t, f_p),
        -m*g*np.sin(theta),
        -k*v,
        -mu*np.abs(normal_force(theta, omega))*np.tanh(omega/eps)
    ])
    labels = ["propulsion Q (N·m)", "gravity Q (N·m)", "linear drag Q (N·m)", "friction Q (N·m)"]

    fig, axes = plt.subplots(4, 1, figsize=(7, 10), sharex=True)
    for ax, q, label in zip(axes, Q, labels):
        ax.plot(sol.t, q)
        ax.set_ylabel(label)
    axes[3].set_xlabel("t (s)")
    fig.tight_layout()
    fig.savefig(out_dir / "forces.png", dpi=150)

    f_p_crit = critical_propulsion()
    theta_zero = grazing_angle(f_p_crit)
    print("F_p,crit = {:.3f} N ({:.3f} mg)".format(f_p_crit, f_p_crit/(m*g)))
    print("F_N = 0 at theta = {:.3f} rad ({:.1f} deg from bottom)".format(
        theta_zero, np.degrees(theta_zero)))
    print("max g-force = {:.2f} g".format(asymptotic_g_force(f_p_crit)[-1]))
