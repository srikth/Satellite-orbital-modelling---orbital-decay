
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# ---- Constants (km, s) ------------------------------------------------------
MU = 398600.4418            # Earth gravitational parameter, km^3/s^2
RE = 6378.137               # Earth equatorial radius, km
J2 = 1.08263e-3
OMEGA_E = np.array([0.0, 0.0, 7.2921159e-5])   # Earth rotation, rad/s

# ---- Satellite --------------------------------------------------------------
CD, AREA, MASS = 2.2, 1.0, 100.0                # drag coeff, m^2, kg
B = CD * AREA / MASS                            # ballistic term, m^2/kg

# ---- Exponential atmosphere (altitude km, density kg/m^3, scale height km) ---
ATM = np.array([
    (0, 1.225, 7.249), (25, 3.899e-2, 6.349), (30, 1.774e-2, 6.682), (40, 3.972e-3, 7.554),
    (50, 1.057e-3, 8.382), (60, 3.206e-4, 7.714), (70, 8.770e-5, 6.549), (80, 1.905e-5, 5.799),
    (90, 3.396e-6, 5.382), (100, 5.297e-7, 5.877), (110, 9.661e-8, 7.263), (120, 2.438e-8, 9.473),
    (130, 8.484e-9, 12.636), (140, 3.845e-9, 16.149), (150, 2.070e-9, 22.523),
    (180, 5.464e-10, 29.740), (200, 2.789e-10, 37.105), (250, 7.248e-11, 45.546),
    (300, 2.418e-11, 53.628), (350, 9.158e-12, 53.298), (400, 3.725e-12, 58.515),
    (450, 1.585e-12, 60.828), (500, 6.967e-13, 63.822), (600, 1.454e-13, 71.835),
    (700, 3.614e-14, 88.667), (800, 1.170e-14, 124.64), (900, 5.245e-15, 181.05),
    (1000, 3.019e-15, 268.0)])
ATM_H = ATM[:, 0]


def density(alt_km):
    i = max(np.searchsorted(ATM_H, alt_km, side="right") - 1, 0)
    i = min(i, len(ATM) - 1)
    h0, rho0, H = ATM[i]
    return rho0 * np.exp(-(alt_km - h0) / H)


# ---- Equations of motion ----------------------------------------------------
def accel(t, s, use_j2=True, use_drag=True):
    r, v = s[:3], s[3:]
    rn = np.linalg.norm(r)
    a = -MU * r / rn**3
    if use_j2:
        k = 1.5 * J2 * MU * RE**2 / rn**5
        z2 = (r[2] / rn) ** 2
        a += k * np.array([-r[0] * (1 - 5 * z2), -r[1] * (1 - 5 * z2), -r[2] * (3 - 5 * z2)])
    if use_drag:
        v_rel = v - np.cross(OMEGA_E, r)               # velocity relative to rotating air
        vr = np.linalg.norm(v_rel)
        a += -0.5 * density(rn - RE) * B * 1e3 * vr * v_rel   # 1e3 converts units to km/s^2
    return np.concatenate([v, a])


def initial_state(alt_km, inc_deg):
    r0 = RE + alt_km
    v0 = np.sqrt(MU / r0)
    i = np.radians(inc_deg)
    return np.array([r0, 0, 0, 0, v0 * np.cos(i), v0 * np.sin(i)])   # circular orbit


def raan(s):
    h = np.cross(s[:3], s[3:])
    return np.degrees(np.arctan2(h[0], -h[1]))


def sma(s):
    r, v = np.linalg.norm(s[:3]), np.linalg.norm(s[3:])
    return 1.0 / (2.0 / r - v**2 / MU)


# ---- 1. Validate J2: nodal regression vs analytic formula ---------------------
alt0, inc = 300.0, 51.6
s0 = initial_state(alt0, inc)
a0 = sma(s0)
n = np.sqrt(MU / a0**3)
analytic = -1.5 * J2 * (RE / a0) ** 2 * n * np.cos(np.radians(inc))      # rad/s
analytic_deg_day = np.degrees(analytic) * 86400

day = 86400.0
sol = solve_ivp(accel, (0, day), s0, args=(True, False), method="DOP853",
                rtol=1e-10, atol=1e-10)
numeric_deg_day = raan(sol.y[:, -1]) - raan(s0)
print(f"J2 nodal regression  numeric: {numeric_deg_day:.4f} deg/day   "
      f"analytic: {analytic_deg_day:.4f} deg/day")

# ---- 2. Orbital decay with J2 + drag -----------------------------------------
reentry_alt = 120.0                                           # stop below this altitude, km
hit = lambda t, s, *_: np.linalg.norm(s[:3]) - RE - reentry_alt
hit.terminal, hit.direction = True, -1

max_days = 120
sol = solve_ivp(accel, (0, max_days * day), s0, args=(True, True), method="DOP853",
                rtol=1e-9, atol=1e-6, events=hit, dense_output=False,
                t_eval=np.linspace(0, max_days * day, 4000))
t_days = sol.t / day
alt = np.linalg.norm(sol.y[:3], axis=0) - RE

if sol.status == 1:
    life = sol.t_events[0][0] / day
    print(f"Start {alt0:.0f} km, B = {B:.3f} m^2/kg -> re-entry at ~{reentry_alt:.0f} km "
          f"after {life:.1f} days")
else:
    print(f"Still in orbit after {max_days} days (altitude {alt[-1]:.1f} km)")

a_t = np.array([sma(sol.y[:, k]) for k in range(sol.y.shape[1])])
print(f"Semi-major axis lost: {a0 - a_t[-1]:.1f} km")

# ---- 3. Plot ------------------------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(t_days, alt)
ax[0].set_xlabel("Time (days)")
ax[0].set_ylabel("Altitude (km)")
ax[0].set_title("Orbital decay (J2 + drag)")
ax[1].plot(t_days, a_t - RE)
ax[1].set_xlabel("Time (days)")
ax[1].set_ylabel("Semi-major axis minus Earth radius (km)")
ax[1].set_title("Mean altitude")
plt.tight_layout()
plt.savefig("orbit_decay.png", dpi=150)
print("Saved orbit_decay.png")
