"""ICRS spherical geometry and heliocentric systemic-velocity projection."""
import numpy as np

K = 4.74047  # km/s per (kpc mas/yr)
BOUNDARY_TOL_RAD = 1e-12  # floating point tolerance, not a physical buffer


def basis(ra_deg, dec_deg):
    a, d = np.deg2rad([ra_deg, dec_deg])
    return np.array([[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)],
                     [-np.sin(a), np.cos(a), 0.],
                     [-np.sin(d)*np.cos(a), -np.sin(d)*np.sin(a), np.cos(d)]])


def angular_separation(ra1, dec1, ra2, dec2):
    """Stable great-circle separation in radians, including poles and RA wrap."""
    n1, n2 = basis(ra1, dec1)[0], basis(ra2, dec2)[0]
    return float(np.arctan2(np.linalg.norm(np.cross(n1, n2)), np.dot(n1, n2)))


def elliptical_radius(ra, dec, center_ra, center_dec, ellipticity=None, pa_deg=None):
    """Great-circle radius / PA (north through east), not a planar RA offset."""
    b = basis(center_ra, center_dec)
    n = basis(ra, dec)[0]
    theta = angular_separation(ra, dec, center_ra, center_dec)
    circular = (ellipticity is None or pa_deg is None or
                not np.isfinite(ellipticity) or not np.isfinite(pa_deg) or
                not 0 <= ellipticity < 1)
    if circular:
        return theta, theta, None, "circle_fallback"
    bearing = np.arctan2(np.dot(n, b[1]), np.dot(n, b[2]))
    offset = bearing - np.deg2rad(pa_deg)
    radius = np.hypot(theta*np.cos(offset), theta*np.sin(offset)/(1-ellipticity))
    return theta, float(radius), float(np.rad2deg(bearing) % 360), "ellipse"


def spatial_selection(obj, ra, dec):
    theta = angular_separation(ra, dec, obj["ra"], obj["dec"])
    if obj["kind"] == "special":
        limit = np.deg2rad(obj["special"]["space"]["radius_deg"])
        return dict(passed=bool(theta <= limit+BOUNDARY_TOL_RAD), theta_deg=float(np.rad2deg(theta)),
                    radius_deg=float(np.rad2deg(theta)), r_over_rh=None,
                    limit_deg=float(np.rad2deg(limit)), method="special_circle", bearing_deg=None)
    rh = np.deg2rad(obj["rh_arcmin"]/60.)
    radius, bearing, method = theta, None, "gc_circle_10Rh"
    if obj["kind"] == "dwarf":
        theta, radius, bearing, method = elliptical_radius(ra, dec, obj["ra"], obj["dec"],
                                                          obj.get("ellipticity"), obj.get("pa_deg"))
    return dict(passed=bool(radius <= 10*rh+BOUNDARY_TOL_RAD), theta_deg=float(np.rad2deg(theta)),
                radius_deg=float(np.rad2deg(radius)), r_over_rh=float(radius/rh),
                limit_deg=float(np.rad2deg(10*rh)), method=method, bearing_deg=bearing)


def project_systemic_velocity(obj, ra, dec, *, missing_policy="unavailable"):
    """Project mean and its covariance, keeping system D in the PM denominator.

    Variables of the Jacobian are [system D, pmra*, pmdec, heliocentric RV].
    Only the published PM correlation is retained; other unspecified cross
    covariances use an explicitly reported independent approximation.
    Missing components are never imputed. An optional, explicit center-mean
    fallback is reserved for an approved incomplete-perspective policy.
    """
    d = obj["distance"]
    names = ("pmra", "pmdec", "rv")
    values = [obj.get(k) for k in names]
    rotation = basis(ra, dec)[[1, 2, 0]] @ basis(obj["ra"], obj["dec"])[[1, 2, 0]].T
    transform = np.diag([1/(K*d), 1/(K*d), 1.]) @ rotation @ np.diag([K*d, K*d, 1.])
    errors = [obj.get(k+"_error") for k in ("distance",)+names]
    cov = np.zeros((4, 4))
    for i, err in enumerate(errors):
        if err is not None and np.isfinite(err) and err >= 0:
            cov[i, i] = err**2
    rho = obj.get("pm_corr")
    if rho is not None and errors[1] is not None and errors[2] is not None:
        cov[1, 2] = cov[2, 1] = rho*errors[1]*errors[2]
    predictions = {}
    for i, name in enumerate(names):
        if values[i] is None:
            predictions[name] = dict(mean=None, error=None, status="structure_mean_missing")
            continue
        required = np.abs(transform[i]) > 1e-12
        missing = [names[j] for j in range(3) if required[j] and values[j] is None]
        if missing:
            if missing_policy == "center_mean":
                predictions[name] = dict(mean=values[i], error=errors[i+1],
                    status="center_mean_incomplete_perspective", missing_components=missing,
                    note="缺系统速度分量，保留文献中心均值；未作完整透视修正")
            else:
                predictions[name] = dict(mean=None, error=None, status="incomplete_perspective",
                                         missing_components=missing)
            continue
        v = np.array([x if x is not None else 0. for x in values])
        # Zero is only used in algebraically zero coefficients at the center.
        mean = float(transform[i] @ v)
        jac = np.zeros(4)
        jac[1:] = transform[i]
        if i < 2:
            jac[0] = -rotation[i, 2]*v[2]/(K*d*d)
        else:
            jac[0] = K*(rotation[i, 0]*v[0]+rotation[i, 1]*v[1])
        needed_errors = np.abs(jac) > 1e-12
        absent_errors = [k for k, need, e in zip(("distance",)+names, needed_errors, errors) if need and e is None]
        error = None if absent_errors else float(np.sqrt(max(0., jac @ cov @ jac)))
        predictions[name] = dict(mean=mean, error=error, status="projected" if not absent_errors else "system_error_missing",
                                 jacobian=jac.tolist(), missing_errors=absent_errors)
    return dict(components=predictions, method="ICRS_heliocentric_cartesian_projection",
                distance_for_pm_kpc=d, covariance_order=["distance", "pmra", "pmdec", "rv"],
                systemic_covariance=cov.tolist(), pm_correlation=rho,
                error_assumption="保留已发布 PM 相关系数，其余未提供的系统均值交叉协方差采用独立近似",
                missing_policy=missing_policy)
