"""Stop rule for the U1 solution runs: stop 100 ps after the target Cu has landed, or at 3 ns.

Landed = target height (z(target) - mean z(topCu), as in PLUMED) below 2.25 A in 10 consecutive checks (10 ps at a
check every 1 ps). The landing time is the first of those 10 checks.

    from landing_stop import LandingStop, Landed
    stop = LandingStop(atoms, dyn, target=55, top=[1, 7, ...], timestep_fs=0.5)   # 0-based indices
    dyn.attach(stop, interval=2000)                                               # every 1 ps at 0.5 fs
    try:
        dyn.run(6_000_000)                                                        # 3 ns cap
    except Landed:
        pass
    json.dump(stop.state, open("landing.json", "w"))
"""
import numpy as np

H_LAND, N_LAND, AFTER_PS = 2.25, 10, 100.0


class Landed(Exception):
    pass


class LandingStop:
    def __init__(self, atoms, dyn, target, top, timestep_fs=0.5):
        self.atoms, self.dyn, self.target, self.top, self.dt = atoms, dyn, target, list(top), timestep_fs
        self.n_below, self.state = 0, dict(t_land_ps=None, t_stop_ps=None, h_min=np.inf)

    def __call__(self):
        p = self.atoms.positions
        h = p[self.target, 2] - p[self.top, 2].mean()
        t = self.dyn.nsteps * self.dt / 1000.0
        self.state["h_min"] = float(min(self.state["h_min"], h))
        if self.state["t_land_ps"] is None:
            self.n_below = self.n_below + 1 if h < H_LAND else 0
            if self.n_below >= N_LAND:
                self.state["t_land_ps"] = t - (N_LAND - 1)
                print(f"landed at {self.state['t_land_ps']:.0f} ps (h {h:.2f} A)", flush=True)
        elif t >= self.state["t_land_ps"] + AFTER_PS:
            self.state["t_stop_ps"] = t
            raise Landed
