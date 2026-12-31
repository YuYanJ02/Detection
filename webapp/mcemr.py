"""Position-only transformation for the orbit viewer, independent of propagation."""
import numpy as np
from scipy.interpolate import CubicSpline


def unit(vectors):
    lengths = np.linalg.norm(vectors, axis=-1, keepdims=True)
    if not np.all(np.isfinite(lengths)) or np.any(lengths < 1e-10):
        raise ValueError("月球星历不能确定地月旋转系")
    return vectors / lengths


def basis(moon, velocity):
    """Rows are MCEMR unit axes in J2000, following the project's STK EMR axes."""
    x = unit(moon)
    z = unit(np.cross(velocity, x))  # -Z is aligned with orbital angular momentum
    y = np.cross(z, x)
    return np.stack((x, y, z), axis=-2)


class MoonFrame:
    def __init__(self, times, moon, observer_idx, target_idx):
        # Derive orientation on the exact, potentially non-uniform plot epochs.
        # Cap spline size for long, high-rate observation files.
        grid = np.linspace(0, len(times)-1, min(len(times), 8193), dtype=int)
        ephemeris = CubicSpline(times[grid], moon[grid], axis=0)
        self.mid = int(np.argmin(np.abs(times - (times[0] + times[-1])/2)))
        self.idx = np.unique(np.r_[observer_idx, target_idx, self.mid])
        self.origin = moon[self.idx]
        self.axes = basis(self.origin, ephemeris(times[self.idx], 1))

    def orbit(self, positions, indices):
        at = np.searchsorted(self.idx, indices)
        relative = positions[indices] - self.origin[at]
        xyz = np.einsum("nij,nj->ni", self.axes[at], relative)
        return {name: np.round(axis, 3).tolist() for name, axis in zip("xyz", xyz.T)}

    def reference(self, sun):
        i = np.searchsorted(self.idx, self.mid)
        moon, rotation = self.origin[i], self.axes[i]
        return dict(earth_x=-float(np.linalg.norm(moon)),
                    sun_dir=(rotation @ unit(sun[self.mid] - moon)).tolist(),
                    earth_sun_dir=(rotation @ unit(sun[self.mid])).tolist())
