import numpy as np
from build.fitting_ransac import fitting_ransac


def fit_line_ransac(x, y, threshold, samples=2, prob=0.99):
    """
    Fitting line into set of points with coordinates `x, y` using simple linear regression with line equation
    `y = params[0] + params[1] * x` using RANSAC algorithm with number of samples `samples >= 2` and
    target 'success' probability`prob`
    """
    params, inliers, success = fitting_ransac.fit_line_ransac(x, y, len(x), samples, threshold, prob)

    if success == 0:
        raise ValueError("Unable to fit line")

    return params, inliers.astype(bool)


def fit_line2d_ransac(x, y, threshold, weights=None, samples=2, prob=0.99):
    """
    Fitting line into set of points with coordinates `x, y` using principal axes of the set of points considered
    as the point mass. Ths points masses are specified in `weights` array.
    Finding line parameters for trigonometric line representation. The line parameters are:
    * params[0] is angle between X-axis and perpendicular to the line from origin `theta`
    * params[1] is length of the perpendicular `rho`
    RANSAC algorithm with number of samples `samples` and target 'success' probability `prob` is used
    Canonical line equation can be obtained as `cos(theta) * x + sin(theta) * y - rho == 0`
    """
    if weights is None:
        weights = np.ones(len(x))

    params, inliers, success = fitting_ransac.fit_line2d_ransac(x, y, weights, len(x), samples, threshold, prob)

    if success == 0:
        raise ValueError("Unable to fit lin2de")

    return params, inliers.astype(bool)


def fit_circle_ransac(x, y, threshold, samples=3, prob=0.99):
    """
    Fitting a circle to a set of points involves solving a linearized least squares problem and using the
    RANSAC algorithm with number of samples `samples >= 3` and target 'success' probability `prob`.
    The circle parameters are:
    * params[0] is x-coordinate of circle center `x0`,
    * params[1] is y-coordinate of circle center `y0`,
    * params[2] is circle radius `r`
    """
    params, inliers, success = fitting_ransac.fit_circle_ransac(x, y, len(x), samples, threshold, prob)

    if success == 0:
        raise ValueError("Unable to fit circle")

    return params, inliers.astype(bool)


def fit_ellipse_ransac(x, y, threshold, samples=6, prob=0.99):
    """
    Fitting ellipse in the set of points using direct least squares method described in paper
    Halir and Flusser 'NUMERICALLY STABLE DIRECT LEAST SQUARES FITTING OF ELLIPSES`
    https://autotrace.sourceforge.net/WSCG98.pdf
    Ellipse parameters are `params = [x0, y0, ap, bp, phi, a, b, c, d, f, g]`, where:
    * `x0, y0` are coordinates of the ellipse center
    * `ap, bp` are the sizes of major and minor semi-axes of ellipse
    * `phi` is counterclockwise angle between major axis and x-axis
    * `a, b, c, d, f, g` coefficients of canonic equation `a * x ** 2 + b * x * y + c * y ** 2 + d * x + f * y + g == 0`
    RANSAC algorithm with number of samples `samples >= 5` and target 'success' probability `prob` is used
    """
    params, inliers, success = fitting_ransac.fit_ellipse_ransac(x, y, len(x), samples, threshold, prob)

    if success == 0:
        raise ValueError("Unable to fit ellipse")

    return params, inliers.astype(bool)
