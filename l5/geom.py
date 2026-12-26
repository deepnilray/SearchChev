"""Geometry shared by the probe and the search: Uranus L5 point, two-body propagation, projection."""
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
import astropy.units as u

GM = 2.9591220828559115e-4  # AU^3/day^2 (Sun)
EPS = np.radians(23.4392911)  # J2000 obliquity

def _hel(body, jd):
    t = Time(jd, format="jd", scale="tdb")
    with solar_system_ephemeris.set("builtin"):
        p, v = get_body_barycentric_posvel(body, t)
        ps, vs = get_body_barycentric_posvel("sun", t)
    return (p - ps).xyz.to(u.au).value.T, (v - vs).xyz.to(u.au / u.day).value.T  # ICRS-equatorial

def earth_helio(jd):
    return _hel("earth", jd)

def rot(axis, ang, vec):
    axis = axis / np.linalg.norm(axis)
    c, s = np.cos(ang), np.sin(ang)
    return vec * c + np.cross(axis, vec) * s + axis * np.dot(axis, vec) * (1 - c)

def l5_state(jd):
    """Heliocentric state of the Uranus L5 point (Uranus rotated -60 deg about its orbit normal)."""
    r, v = _hel("uranus", jd)
    r, v = np.atleast_2d(r)[0], np.atleast_2d(v)[0]
    n = np.cross(r, v)
    return rot(n, -np.pi / 3, r), rot(n, -np.pi / 3, v)

def radec(vec):
    vec = np.atleast_2d(vec)
    d = np.linalg.norm(vec, axis=-1)
    ra = np.degrees(np.arctan2(vec[..., 1], vec[..., 0])) % 360
    dec = np.degrees(np.arcsin(vec[..., 2] / d))
    return ra, dec, d

def elongation(jd, helio_pos):
    e, _ = earth_helio(jd)
    e = np.atleast_2d(e)[0]
    g = helio_pos - e
    return np.degrees(np.arccos(np.dot(g, -e) / (np.linalg.norm(g) * np.linalg.norm(e))))

def l5_opposition_jd(year):
    jds = np.arange(Time(f"{year}-01-01").jd, Time(f"{year}-12-31").jd, 1.0)
    el = np.array([elongation(j, l5_state(j)[0]) for j in jds])
    return float(jds[int(np.argmax(el))]), float(el.max())

def propagate(r0, v0, dt):
    """Two-body propagation, universal-variable free: fixed-step RK4 in days. r0,v0: (N,3); dt: (M,) days -> (M,N,3)."""
    r0 = np.atleast_2d(r0).astype(float); v0 = np.atleast_2d(v0).astype(float)
    dt = np.asarray(dt, float)
    out = np.empty((len(dt), len(r0), 3))
    order = np.argsort(dt)
    def acc(r):
        d = np.linalg.norm(r, axis=1, keepdims=True)
        return -GM * r / d**3
    for sign in (1.0, -1.0):
        idx = [i for i in order if (dt[i] >= 0) == (sign > 0)]
        idx = sorted(idx, key=lambda i: abs(dt[i]))
        r, v, t = r0.copy(), v0.copy(), 0.0
        for i in idx:
            T = abs(dt[i])
            while t < T - 1e-12:
                h = min(1.0, T - t) * sign
                k1v = acc(r); k1r = v
                k2v = acc(r + 0.5 * h * k1r); k2r = v + 0.5 * h * k1v
                k3v = acc(r + 0.5 * h * k2r); k3r = v + 0.5 * h * k2v
                k4v = acc(r + h * k3r); k4r = v + h * k3v
                r = r + h / 6 * (k1r + 2 * k2r + 2 * k3r + k4r)
                v = v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
                t += abs(h)
            out[i] = r
    return out
