import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid

import Project_1 as cm

def test_work_energy_with_all_forces():
    # Change in energy must equal the work done by propulsion, drag, and friction.
    t = np.linspace(0, 50*cm.tau, 5001)
    sol = solve_ivp(cm.dSdt, [0, t[-1]], [0.0, 0.0], t_eval=t, rtol=1e-8, atol=1e-8)
    theta, omega = sol.y
    v = cm.r*omega
    friction = cm.mu*np.abs(cm.normal_force(theta, omega))*np.tanh(omega/cm.eps)
    power = (cm.f_p - cm.k*v - friction)*v
    work = cumulative_trapezoid(power, t, initial=0)
    energy = 0.5*cm.m*v**2 - cm.m*cm.g*cm.r*np.cos(theta)
    assert np.max(np.abs(energy - energy[0] - work)) < 1e-5*np.max(np.abs(work))

def test_critical_propulsion_matches_closed_form(monkeypatch):
    # With no linear drag, F_p,crit has a closed form. For mu = 0.10 it is 0.541014 m g.
    monkeypatch.setattr(cm, "k", 0.0)
    monkeypatch.setattr(cm, "mu", 0.10)
    assert abs(cm.critical_propulsion()/(cm.m*cm.g) - 0.541014) < 5e-6

def test_completed_lap_events_are_two_pi_apart():
    # Forward laps are +2π apart, so the g-force is compared loop to loop.
    run = solve_ivp(cm.dSdt, [0, 50*cm.tau], [-np.pi/2, 0.0], args=(cm.f_p,),
                    events=cm.completed_lap, rtol=1e-8, atol=1e-8)
    _, S_laps = cm.forward_laps(run)
    theta = S_laps[:, 0]
    assert len(theta) >= 3
    assert np.max(np.abs(np.diff(theta) - 2*np.pi)) < 1e-6

def test_grazing_angle_is_where_normal_force_is_zero():
    # At F_p,crit the first-loop min F_N is zero; report the angle of that sample.
    f_p_crit = cm.critical_propulsion()
    theta_zero = cm.grazing_angle(f_p_crit)
    theta, omega = cm.first_loop_top_half(f_p_crit)
    i = np.argmin(np.abs(theta - theta_zero))
    assert np.pi/2 <= theta_zero <= 1.5*np.pi
    assert abs(cm.normal_force(theta[i], omega[i])) < 1e-8


def test_crossing_without_a_loop_is_not_a_lap():
    # Released above the left vertical with no propulsion, the bead falls through it but never loops.
    run = solve_ivp(cm.dSdt, [0, 20*cm.tau], [-np.pi/2 - 0.2, 0.0], args=(0.0,),
                    events=cm.completed_lap, rtol=1e-8, atol=1e-8)
    assert len(run.t_events[0]) >= 1
    assert len(cm.forward_laps(run)[0]) == 0
