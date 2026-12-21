"""Focusing-mirror pair with six actuators, and a family of mirror surfaces from a beam model.

Two crossed grazing-incidence mirrors (Kirkpatrick-Baez geometry) focus X-rays; the response is the flux through a
round pinhole of 300 nm at the focus. Geometry: the design table of the SRX nano-focusing pair at NSLS-II
(Nazaretski et al., J. Synchrotron Rad. 2022, 29, 1284-1291, Table 1, doi:10.1107/S1600577522007056);
selftest_geometry reproduces twelve entries of that table.
Each mirror has three actuators: pitch, and the two couples of a bender, which act as defocus and coma.
The published description of the SRX mirrors mentions no bender: the bender is an addition, as found on other pairs.

A surface is the sum of up to three independent draws: polishing error (power-law spectrum), mount and heat load
(finite-difference Euler-Bernoulli beam on two supports, with gravity, clamps and absorbed power as random inputs) and
metrology error. The beam model samples plausible surfaces; it does not predict the surface of a real mirror.

The first part is copied unchanged from the package accbo of the first author (modules kbopt and feagen, commit
6a0887a, repository not public). The last part, Flux, evaluates the same optics fast enough for a design study.
Imported by scripts 52 and 53.
"""
import numpy as np

H_KEV_M = 1.23984193e-9          # h*c in keV*m


FWHM_PER_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))


class Axis:
    """One focusing mirror of the pair, in its own (meridional) plane."""

    def __init__(self, name, p, q, length, theta, source_fwhm, slope_err):
        self.name = name
        self.p = p                      # source-to-mirror distance, m
        self.q = q                      # mirror-to-focus distance, m
        self.length = length            # active length along the mirror, m
        self.theta = theta              # grazing incidence angle, rad
        self.source_fwhm = source_fwhm  # m
        self.slope_err = slope_err      # rms slope error, rad

    @property
    def aperture(self):
        """Projected aperture seen by the beam, m."""
        return self.length * self.theta

    @property
    def na(self):
        return 0.5 * self.aperture / self.q

    @property
    def demag(self):
        return self.q / self.p

    def diffraction_limit(self, energy_kev):
        """FWHM of the diffraction-limited focus, m."""
        return (H_KEV_M / energy_kev) / (2.0 * self.na)

    def source_limit(self):
        """FWHM of the demagnified source, m."""
        return self.source_fwhm * self.demag

    def slope_limit(self):
        """FWHM of the geometric blur from rms slope error, m.

        Two factors of theta cancel: a height-slope error e deflects the ray by
        2e regardless of incidence angle, giving a transverse blur 2*e*q.
        """
        return FWHM_PER_SIGMA * 2.0 * self.slope_err * self.q

    def design_focus(self, energy_kev):
        """Quadrature sum of the three contributions, m."""
        return float(np.hypot(
            np.hypot(self.diffraction_limit(energy_kev), self.source_limit()),
            self.slope_limit()))

    def depth_of_focus(self, energy_kev):
        return (H_KEV_M / energy_kev) / (2.0 * self.na ** 2)


# SRX nano-KB, Table 1.  Rhodium coating covers 5-20 keV; the table's coherence
# and diffraction numbers are quoted at 10 keV.
SRX_H = Axis("horizontal", p=15.16, q=0.130, length=0.110, theta=3.0e-3,
             source_fwhm=10.0e-6, slope_err=50.0e-9)


SRX_V = Axis("vertical", p=65.63, q=0.310, length=0.210, theta=3.0e-3,
             source_fwhm=17.6e-6, slope_err=70.0e-9)


SRX_ENERGY_KEV = 10.0


def selftest_geometry(tol=0.03):
    """Reproduce the published design table.  Returns (ok, rows).

    Guards every downstream result: if the geometry does not reproduce the
    table, the landscapes are not SRX landscapes and nothing built on them means
    what it claims.
    """
    published = {
        ("horizontal", "aperture_um"): 330.0,
        ("vertical", "aperture_um"): 630.0,
        ("horizontal", "na"): 1.27e-3,
        ("vertical", "na"): 1.02e-3,
        ("horizontal", "diffraction_nm"): 49.0,
        ("vertical", "diffraction_nm"): 61.0,
        ("horizontal", "source_nm"): 86.0,
        ("vertical", "source_nm"): 83.0,
        ("horizontal", "slope_nm"): 30.0,
        ("vertical", "slope_nm"): 101.0,
        ("horizontal", "design_nm"): 103.0,
        ("vertical", "design_nm"): 144.0,
    }
    rows, ok = [], True
    for ax in (SRX_H, SRX_V):
        got = {
            "aperture_um": ax.aperture * 1e6,
            "na": ax.na,
            "diffraction_nm": ax.diffraction_limit(SRX_ENERGY_KEV) * 1e9,
            "source_nm": ax.source_limit() * 1e9,
            "slope_nm": ax.slope_limit() * 1e9,
            "design_nm": ax.design_focus(SRX_ENERGY_KEV) * 1e9,
        }
        for key, value in got.items():
            ref = published[(ax.name, key)]
            rel = abs(value - ref) / ref
            passed = rel <= tol
            ok &= passed
            rows.append((ax.name, key, value, ref, rel, passed))
    return ok, rows


def height_error(axis, n_pupil, psd_exponent, slope_rms, rng):
    """Mirror height error across the projected aperture, m.

    Drawn as a power-law process, PSD proportional to f**(-psd_exponent), which
    is how polished-mirror metrology is reported.  Piston is removed; tilt and
    curvature are kept, because those are exactly what the actuators can cancel
    and their presence is what puts the optimum away from the nominal setting.
    Amplitude is set by the rms *slope*, the quantity the design table specifies.
    """
    freq = np.fft.rfftfreq(n_pupil, d=1.0 / n_pupil)
    amp = np.zeros_like(freq)
    amp[1:] = freq[1:] ** (-0.5 * psd_exponent)
    phase = rng.uniform(0.0, 2.0 * np.pi, size=freq.shape)
    spec = amp * np.exp(1j * phase)
    h = np.fft.irfft(spec, n=n_pupil)
    h -= h.mean()
    # The slope spec is a property of the mirror surface, so the gradient is
    # taken along the physical length (110/210 mm), not across the projected
    # aperture (330/630 um).  Normalising on the aperture understates the height
    # error by the grazing angle, 3e-3, and the figure error then does nothing.
    ds = axis.length / n_pupil
    slope = np.gradient(h, ds)
    h *= slope_rms / slope.std()
    return h


def focal_intensity(axis, energy_kev, h, pitch, defocus, coma=0.0,
                    n_pupil=512, n_fft=4096):
    """Coherent focal-plane intensity, convolved with the demagnified source.

    pitch   -- pitch error, rad.  Reflection doubles it, walking the focus by
               2*pitch*q, so it enters the pupil as a linear phase.
    defocus -- focal-plane shift, m, entering as a quadratic pupil phase.
    coma    -- cubic pupil phase, in waves of optical path difference at the
               pupil edge.

    A mechanically bent mirror is driven by two couples, upstream and
    downstream.  Their sum sets a curvature uniform along the mirror and their
    difference a curvature varying linearly along it; integrating twice, the
    first is a quadratic height term and the second a cubic one.  So the two
    actuators of one bender map to defocus and coma, and a single-actuator
    model carries only half of the device.  Coma is the term that matches the
    ellipse and suppresses the one-sided flare; it has no counterpart in a
    pure-defocus model.

    Returns (u, I) with u in m at the focal plane and I normalised to unit sum.
    """
    lam = H_KEV_M / energy_kev
    a = axis.aperture
    x = (np.arange(n_pupil) - 0.5 * (n_pupil - 1)) * (a / n_pupil)

    phi = np.zeros(n_pupil)
    if h is not None:
        phi += (4.0 * np.pi / lam) * axis.theta * h
    phi += (2.0 * np.pi / lam) * (2.0 * pitch) * x
    phi += (np.pi * defocus / (lam * axis.q ** 2)) * x ** 2
    if coma:
        # Legendre P3 rather than a raw cubic: a raw s**3 term carries tilt as
        # well as coma, so with pitch held fixed the coma actuator would partly
        # be correcting tilt and its fitted value would not match the mirror's
        # cubic content.  P1, P2, P3 span the same set as s, s**2, s**3, so
        # nothing reachable is lost; each actuator now moves one mode.
        t = 2.0 * x / a
        phi += 2.0 * np.pi * coma * 0.5 * (5.0 * t ** 3 - 3.0 * t)

    pupil = np.zeros(n_fft, dtype=complex)
    lo = (n_fft - n_pupil) // 2
    pupil[lo:lo + n_pupil] = np.exp(1j * phi)

    field = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(pupil)))
    inten = np.abs(field) ** 2

    dx = a / n_pupil
    du = lam * axis.q / (n_fft * dx)
    u = (np.arange(n_fft) - n_fft // 2) * du

    sigma = axis.source_limit() / FWHM_PER_SIGMA
    if sigma > 0:
        half = int(np.ceil(4.0 * sigma / du))
        k = np.exp(-0.5 * ((np.arange(-half, half + 1) * du) / sigma) ** 2)
        k /= k.sum()
        inten = np.convolve(inten, k, mode="same")

    return u, inten / inten.sum()


PINHOLE = 300e-9      # circular pinhole diameter at the focal plane, m


PITCH_HALF = 800e-9   # actuator half-range, rad


DEFOCUS_DOF = 1.5     # actuator half-range, in depths of focus


#: Coma actuator half-range per axis, waves of OPD at the pupil edge, set to
#: cover the 95th percentile of the family's own cubic content (0.57 waves
#: horizontal, 1.70 vertical) with margin.
COMA_HALF = {"horizontal": 0.70, "vertical": 1.90}


def build_landscape_states(sh, sv, hh, hv, energy_kev=SRX_ENERGY_KEV,
                           pinhole=PINHOLE, n_grid=512, span=800e-9):
    """Pinhole flux for every pair of mirror states; normalised to its own max.

    `sh`, `sv` are (n, 2) or (n, 3) actuator settings from `mirror_states`.
    """
    ug = (np.arange(n_grid) - n_grid // 2) * (2 * span / n_grid)

    def profiles(ax, s):
        out = np.empty((len(s), len(ug)))
        for k, row in enumerate(s):
            coma = row[2] if len(row) > 2 else 0.0
            u, I = focal_intensity(ax, energy_kev, None if hh is None else
                                   (hh if ax is SRX_H else hv),
                                   row[0], row[1], coma=coma)
            prof = np.interp(ug, u, I, left=0.0, right=0.0)
            inside = I[(u >= ug[0]) & (u <= ug[-1])].sum()
            tot = prof.sum()
            out[k] = prof / tot * inside if tot > 0 else prof
        return out

    Ih = profiles(SRX_H, sh)
    Iv = profiles(SRX_V, sv)
    M = ((ug[:, None] ** 2 + ug[None, :] ** 2) <= (0.5 * pinhole) ** 2).astype(float)
    F = Ih @ M @ Iv.T
    peak = float(F.max())
    return F.ravel() / peak, peak


# ---------------------------------------------------------------- surfaces from the beam model

# silicon substrate, handbook values
E_SI, RHO_SI, ALPHA_SI, K_SI = 165e9, 2330.0, 2.6e-6, 148.0


G_ACC = 9.81


BESSEL_FROM_END = 0.2203                 # supports at this fraction of L from each end


SUP_FRAC = 0.5 - BESSEL_FROM_END         # ... i.e. this fraction from the centre


#: central guess for the mount and thermal inputs, and the width drawn around it
FEA_CENTRE = dict(thickness=5.0e-3, width=30.0e-3, clamp_n=5.0, power_w=0.1,
                  patch_mm=5.0, foot_sigma_frac=0.25, foot_offset_frac=0.0)


#: log-normal width per input.  Section geometry is measured with a micrometer, so its
#: uncertainty is small; the badly-known inputs are the clamp preload and the absorbed
#: power.  Giving thickness a 30% width was an error: deflection goes as 1/t^3, so it
#: swamped the family with uncertainty in a quantity anyone can measure.
FEA_WIDTH = dict(thickness=0.02, width=0.02, clamp_n=0.50, power_w=0.50,
                 patch_mm=0.20, foot_sigma_frac=0.30, foot_offset_frac=0.10)


#: Profiler accuracy is quoted as a SLOPE rms (an LTP or NOM measures slope), and its
#: error is correlated, dominated by reference drift.  Drawing white height jitter at
#: the profiler's height accuracy was an error: differentiating white noise at the pupil
#: pitch produced thousands of nrad and swamped the real figure error.
METROLOGY_SLOPE_RMS = 50e-9


METROLOGY_PSD_EXPONENT = 2.0


ACTUATOR_OFFSET_FRAC, ACTUATOR_GAIN_FRAC = 0.03, 0.03


def _beam_solve(x, q, EI, L, support="point", pad_mm=3.0):
    """EI w'''' = q with free ends and the two supports held at zero."""
    n = len(x)
    h = x[1] - x[0]
    A = np.zeros((n, n))
    b = q * h ** 4 / EI
    for i in range(2, n - 2):
        A[i, i - 2:i + 3] = [1, -4, 6, -4, 1]
    A[0, 0:3] = [1, -2, 1]; b[0] = 0.0
    A[1, 0:4] = [-1, 3, -3, 1]; b[1] = 0.0
    A[-1, -3:] = [1, -2, 1]; b[-1] = 0.0
    A[-2, -4:] = [-1, 3, -3, 1]; b[-2] = 0.0
    for s in (-SUP_FRAC * L, SUP_FRAC * L):
        if support == "pad":
            js = np.flatnonzero(np.abs(x - s) <= 0.5 * pad_mm * 1e-3)
            if len(js) == 0:
                js = [int(np.argmin(np.abs(x - s)))]
        else:
            js = [int(np.argmin(np.abs(x - s)))]
        for j in js:
            A[j, :] = 0.0
            A[j, j] = 1.0
            b[j] = 0.0
    return np.linalg.solve(A, b)


def beam_height(axis, p, n_pupil, support="point"):
    """Mount and thermal height perturbation across the pupil, in metres."""
    L = axis.length
    n = max(401, min(1601, n_pupil))
    x = np.linspace(-L / 2, L / 2, n)
    dx = x[1] - x[0]
    EI = E_SI * p["width"] * p["thickness"] ** 3 / 12.0

    q = -RHO_SI * G_ACC * p["width"] * p["thickness"] * np.ones(n)   # gravity
    for s in (-SUP_FRAC * L, SUP_FRAC * L):                          # clamp patches
        m = np.abs(x - s) <= 0.5 * p["patch_mm"] * 1e-3
        if m.any():
            q[m] += -p["clamp_n"] / (m.sum() * dx)
    w = _beam_solve(x, q, EI, L, support=support, pad_mm=p["patch_mm"])

    # absorbed power -> through-thickness dT -> local curvature alpha*dT/t
    sig = max(p["foot_sigma_frac"], 0.02) * L
    foot = np.exp(-0.5 * ((x - p["foot_offset_frac"] * L) / sig) ** 2)
    foot /= foot.sum() * dx
    kappa = ALPHA_SI * (p["power_w"] * foot / p["width"]) / K_SI
    wt = np.cumsum(np.cumsum(kappa) * dx) * dx
    j1 = int(np.argmin(np.abs(x + SUP_FRAC * L)))
    j2 = int(np.argmin(np.abs(x - SUP_FRAC * L)))
    sl = (wt[j2] - wt[j1]) / (x[j2] - x[j1])
    wt = wt - (wt[j1] + sl * (x - x[j1]))

    tot = w + wt
    return np.interp(np.linspace(-L / 2, L / 2, n_pupil), x, tot)


def draw_fea_params(rng):
    """Mount and thermal inputs around the central guess, plus the support model."""
    p = {k: float(v * np.exp(rng.normal(0.0, FEA_WIDTH[k])))
         if k != "foot_offset_frac" else 0.0
         for k, v in FEA_CENTRE.items()}
    p["foot_offset_frac"] = float(rng.normal(0.0, FEA_WIDTH["foot_offset_frac"]))
    return p, ("pad" if rng.random() < 0.5 else "point")


def draw_actuator_error(rng, with_coma=True):
    """Offset and gain per actuator: commanded -> actual.  Offsets move the optimum."""
    k = 3 if with_coma else 2
    return dict(offset=rng.normal(0.0, ACTUATOR_OFFSET_FRAC, k),
                gain=1.0 + rng.normal(0.0, ACTUATOR_GAIN_FRAC, k))


def draw_member(rng, n_pupil=512, psd_exponent=3.0, slope_mult=None,
                sources=("figure", "fea", "metrology"), slope_range=(1.0, 30.0)):
    """One family member: total height maps for both mirrors, plus what produced them."""
    if slope_mult is None:
        lo, hi = slope_range
        slope_mult = float(np.exp(rng.uniform(np.log(lo), np.log(hi))))
    p, support = draw_fea_params(rng)
    out = {}
    for ax in (SRX_H, SRX_V):
        h = np.zeros(n_pupil)
        if "figure" in sources:
            h = h + height_error(ax, n_pupil, psd_exponent, ax.slope_err * slope_mult, rng)
        if "fea" in sources:
            h = h + beam_height(ax, p, n_pupil, support=support)
        if "metrology" in sources:
            h = h + height_error(ax, n_pupil, METROLOGY_PSD_EXPONENT,
                                 METROLOGY_SLOPE_RMS, rng)
        out[ax.name] = h
    return dict(hh=out["horizontal"], hv=out["vertical"], slope_mult=slope_mult,
                fea=p, support=support, act=draw_actuator_error(rng), sources=tuple(sources))


def selftest_beam(tol=0.15):
    """The sag minimum must land at the Bessel points, which fixes the support frac."""
    p = dict(FEA_CENTRE); p["clamp_n"] = 0.0; p["power_w"] = 0.0
    L = SRX_H.length
    fr = np.linspace(0.18, 0.45, 28)
    sag = []
    for f in fr:
        global SUP_FRAC
        keep, SUP_FRAC = SUP_FRAC, float(f)
        try:
            sag.append(np.abs(beam_height(SRX_H, p, 801)).max())
        finally:
            SUP_FRAC = keep
    best = float(fr[int(np.argmin(sag))])
    ok = abs(best - (0.5 - BESSEL_FROM_END)) <= tol * (0.5 - BESSEL_FROM_END)
    return ok, best, 0.5 - BESSEL_FROM_END


# ---------------------------------------------------------------- fast evaluation for the design study

class Flux:
    """Pinhole flux of one family member as a function of six actuator settings in the unit cube.

    The settings are the commanded ones, in the order pitch, defocus, coma of the horizontal mirror, then of the
    vertical one; the member's actuator offset and gain act on them. Same optics as build_landscape_states. The field
    is needed only within the pinhole plus the source blur, where it has few degrees of freedom, so the pupil integral
    is projected on that subspace (singular values above 1e-6 of the largest).
    """
    _cache = {}

    def __init__(self, member, n_pupil=512, n_fft=4096, energy_kev=SRX_ENERGY_KEV):
        self.lam = H_KEV_M / energy_kev
        self.act, self.phase, self.B = member["act"], [], []
        if (n_pupil, n_fft) not in Flux._cache:
            Flux._cache[n_pupil, n_fft] = self._operators(n_pupil, n_fft)
        self.U, self.R, self.W = Flux._cache[n_pupil, n_fft]
        for ax, h in ((SRX_H, member["hh"]), (SRX_V, member["hv"])):
            x = (np.arange(n_pupil) - 0.5 * (n_pupil - 1)) * (ax.aperture / n_pupil)
            t = 2.0 * x / ax.aperture
            half = (PITCH_HALF, DEFOCUS_DOF * ax.depth_of_focus(energy_kev), COMA_HALF[ax.name])
            basis = np.stack([(4 * np.pi / self.lam) * x, (np.pi / (self.lam * ax.q ** 2)) * x ** 2,
                              np.pi * (5 * t ** 3 - 3 * t)])
            g, o = np.asarray(self.act["gain"]), np.asarray(self.act["offset"])
            hw = np.array(half)
            self.B.append(((2 * g * hw)[:, None] * basis).astype(np.float32))
            self.phase.append(((4 * np.pi / self.lam) * ax.theta * h + ((o - g) * hw) @ basis).astype(np.float32))

    def _operators(self, n_pupil, n_fft, n_grid=512, span=800e-9):
        ug = (np.arange(n_grid) - n_grid // 2) * (2 * span / n_grid)
        M = ((ug[:, None] ** 2 + ug[None, :] ** 2) <= (0.5 * PINHOLE) ** 2).astype(float)
        U, R, T = [], [], []
        for ax in (SRX_H, SRX_V):
            dx = ax.aperture / n_pupil
            x = (np.arange(n_pupil) - 0.5 * (n_pupil - 1)) * dx
            du = self.lam * ax.q / (n_fft * dx)
            u = (np.arange(n_fft) - n_fft // 2) * du
            sg = ax.source_limit() / FWHM_PER_SIGMA
            half = int(np.ceil(4.0 * sg / du))
            k = np.exp(-0.5 * ((np.arange(-half, half + 1) * du) / sg) ** 2)
            k /= k.sum()
            i = np.floor(ug / du).astype(int) + n_fft // 2          # linear interpolation onto the common grid
            w = (ug - u[i]) / du
            use = np.abs(ug) <= 0.5 * PINHOLE + 1e-12
            A = np.zeros((n_grid, n_fft))
            for j in np.flatnonzero(use):
                for ii, ww in ((i[j], 1 - w[j]), (i[j] + 1, w[j])):
                    A[j, ii - half:ii + half + 1] += ww * k
            keep = A.any(0)
            F = np.exp(-2j * np.pi * np.outer(x, u[keep]) / (self.lam * ax.q)) / np.sqrt(n_pupil * n_fft)
            a, s, b = np.linalg.svd(F, full_matrices=False)
            r = int((s > 1e-6 * s[0]).sum())
            U.append((a[:, :r] * s[:r]).astype(np.complex64))
            R.append(b[:r].astype(np.complex64))
            T.append(A[:, keep] * (ug[1] - ug[0]) / du)
        return U, R, (T[0].T @ M @ T[1]).astype(np.float32)

    def profile(self, mirror, u3, batch=8192):
        """Focal intensity of one mirror (0 horizontal, 1 vertical) at settings u3, shape (n, 3)."""
        u3 = np.asarray(u3, np.float32)
        out = np.empty((len(u3), self.R[mirror].shape[1]), np.float32)
        for i in range(0, len(u3), batch):
            ph = u3[i:i + batch] @ self.B[mirror] + self.phase[mirror]
            z = np.empty(ph.shape, np.complex64)
            np.cos(ph, out=z.real)
            np.sin(ph, out=z.imag)
            f = (z @ self.U[mirror]) @ self.R[mirror]
            out[i:i + batch] = f.real ** 2 + f.imag ** 2
        return out

    def __call__(self, u6):
        """Flux at n settings, shape (n, 6)."""
        u6 = np.atleast_2d(u6)
        return ((self.profile(0, u6[:, :3]) @ self.W) * self.profile(1, u6[:, 3:])).sum(1)

    def table(self, uh, uv):
        """Flux at every pair of horizontal and vertical settings, shape (len(uh), len(uv))."""
        return (self.profile(0, uh) @ self.W) @ self.profile(1, uv).T
