import numpy as np
from build.fitting import fitting


def fit_line(x, y):
    """
    Fitting line into set of points with coordinates `x, y` using simple linear regression with line equation
    `y = params[0] + params[1] * x`
    """
    params, success = fitting.fit_line(x, y, len(x))

    if success == 0:
        raise ValueError("Unable to fit line")

    return params


def fit_line2d(x, y, weights=None):
    """
    Fitting line into set of points with coordinates `x, y` using principal axes of the set of points considered
    as the point mass. Ths points masses are specified in `weights` array.
    Finding line parameters for trigonometric line representation. The line parameters are:
    * params[0] is angle between X-axis and perpendicular to the line from origin `theta`
    * params[1] is length of the perpendicular `rho`
    Canonical line equation can be obtained as `cos(theta) * x + sin(theta) * y - rho == 0`
    """
    if weights is None:
        weights = np.ones(len(x))

    params, success = fitting.fit_line2d(x, y, weights, len(x))

    if success == 0:
        raise ValueError("Unable to fit line2d")

    return params


def fit_circle(x, y):
    """
    Fitting a circle to a set of points involves solving a linearized least squares problem.
    The circle parameters are:
    * params[0] is x-coordinate of circle center `x0`,
    * params[1] is y-coordinate of circle center `y0`,
    * params[2] is circle radius `r`
    """
    params, success = fitting.fit_circle(x, y, len(x))

    if success == 0:
        raise ValueError("Unable to fit circle")

    return params


def fit_ellipse(x, y):
    """
    Fitting ellipse in the set of points using direct least squares method described in paper
    Halir and Flusser 'NUMERICALLY STABLE DIRECT LEAST SQUARES FITTING OF ELLIPSES`
    https://autotrace.sourceforge.net/WSCG98.pdf
    Ellipse parameters are `params = [x0, y0, ap, bp, phi, a, b, c, d, f, g]`, where:
    * `x0, y0` are coordinates of the ellipse center
    * `ap, bp` are the sizes of major and minor semi-axes of ellipse
    * `phi` is counterclockwise angle between major axis and x-axis
    * `a, b, c, d, f, g` coefficients of canonic equation `a * x ** 2 + b * x * y + c * y ** 2 + d * x + f * y + g == 0`
    """
    params, success = fitting.fit_ellipse(x, y, len(x))

    if success == 0:
        raise ValueError("Unable to fit ellipse")

    return params
