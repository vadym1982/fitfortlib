module fitting
    !------------------------------------------------------------------------------------------------------------------
    !! Routines for fitting curves with `regressor` and `weighted_tegressor` inteface (see `interfaces.f90`)
    !------------------------------------------------------------------------------------------------------------------
    use constants
    use linalg
    use interfaces
    use fitutils

    implicit none

contains

    subroutine fit_line(x, y, n, params, success)
        !----------------------------------------------------------------------------------------------------------
        !! Fitting line into set of points using simple linear regression y = params(1) + params(2) * x
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        integer, intent(in)     :: n            !! Points count
        real(wp), intent(out)   :: params(:)    !! Coefficients of the linear function y = params(1) + params(2) * x
                                                !! Must be a static array or a dynamic array allocated before
        logical, intent(out)    :: success      !! Fitting succes
        !----------------------------------------------------------------------------------------------------------
        real(wp) :: x_mean, y_mean, denom

        if (n < 2) then
            success = .false.
            params(:) = 0.0_wp
            return
        end if

        success = .true.
        x_mean = sum(x) / n
        y_mean = sum(y) / n
        denom = sum((x - x_mean) ** 2)

        if (denom == 0.0_wp) then
            success = .false.
            params(:) = 0.0_wp
            return
        end if

        params(2) = sum((x - x_mean) * (y - y_mean)) / denom
        params(1) = y_mean - params(2) * x_mean
    end subroutine fit_line


    subroutine fit_line2d(x, y, weights, n, params, success)
        !----------------------------------------------------------------------------------------------------------
        !! Fitting line into set of points using principal axes of the set of points considered as the point mass.
        !! Ths points masses are specified in `weights` array.
        !! Finding line parameters for trigonometric line representation. The line parameters are:
        !!  * theta - angle between X-axis and perpendicular to the line from origin
        !!  * rho   - length of the perpendicular
        !! Canonical line equation can be obtained as:
        !!  cos(theta) * x + sin(theta) * y - rho == 0
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)            :: x(:), y(:)   !! Points coordinates
        real(wp), intent(in)            :: weights(:)   !! Points weights
        integer, intent(in)             :: n            !! Number of points
        real(wp), intent(out)           :: params(:)    !! Line parameters:
                                                        !!  * params(1) angle of line perpendicular from origin
                                                        !!  * params(2) length of perpendicular
                                                        !! Must be a static array or a dynamic array allocated before
        logical, intent(out)            :: success      !! Fitting success
        !----------------------------------------------------------------------------------------------------------
        real(wp) :: jx, jy, jxy, x0, y0
        real(wp) :: denom, phi, rho, w_sum
        real(wp), allocatable :: x1(:), y1(:)

        success = .true.

        ! Center of gravity of the points
        w_sum = sum(weights)
        x0 = sum(x * weights) / w_sum
        y0 = sum(y * weights) / w_sum

        ! Moments of inertia of the points
        jx = sum(weights * (x - x0) ** 2)
        jy = sum(weights * (y - y0) ** 2)
        jxy = sum(weights * (x - x0) * (y - y0))

        ! Calculation of the angle for principal axes
        denom = jx - jy
        if (abs(denom) <= spacing(1.0_wp)) then
            if (abs(jxy) <= spacing(1.0_wp)) then
                success = .false.
                return
            else
                phi = pi / 4.0_wp
            end if
        else
            phi = atan(2.0_wp * jxy / denom) / 2.0_wp
        end if

        allocate(x1(n), y1(n))

        ! Finding angle of the minimal inertia
        call rotate(x - x0, y - y0, -phi, x1, y1)

        if (sum((weights * x1) ** 2) > sum((weights * y1) ** 2)) then
            phi = phi + pi / 2.0_wp
        end if

        ! Calculation of the perpendicular length
        call rotate(x, y, -phi, x1, y1)
        rho = sum(x1) / n

        params(1) = phi
        params(2) = rho
    end subroutine fit_line2d


    subroutine fit_circle(x, y, n, params, success)
        !----------------------------------------------------------------------------------------------------------
        !! Fitting circle into set of points by solving linearized least squares problem.
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        integer, intent(in)     :: n            !! Points count
        real(wp), intent(out)   :: params(:)    !! Circle parameters:
                                                !! * params(1) is x-coordinate of circle center,
                                                !! * params(2) is y-coordinate of circle center,
                                                !! * params(3) is circle radius
                                                !! Must be a static array or a dynamic array allocated before
        logical, intent(out)    :: success      !! Fitting succes
        !----------------------------------------------------------------------------------------------------------
        real(wp) :: sx, sy, sx2, sy2, sxy, sx3, sy3, sx2y, sy2x
        real(wp) :: A, B, C, D, E, denom

        if (n < 3) then
            success = .false.
            params(:) = 0.0_wp
            return
        end if

        success = .true.

        sx = sum(x)
        sy = sum(y)
        sx2 = sum(x ** 2)
        sy2 = sum(y ** 2)
        sx3 = sum(x ** 3)
        sy3 = sum(y ** 3)
        sxy = sum(x * y)
        sx2y = sum(x ** 2 * y)
        sy2x = sum(y ** 2 * x)

        A = n * sx2 - sx ** 2
        B = n * sxy - sx * sy
        C = n * sy2 - sy ** 2
        D = 0.5_wp * (n * sy2x - sx * sy2 + n * sx3 - sx * sx2)
        E = 0.5_wp * (n * sx2y - sy * sx2 + n * sy3 - sy * sy2)
        denom = A * C - B * B

        if (denom == 0.0_wp) then
            success = .false.
            params(:) = 0.0_wp
            return
        end if

        params(1) = (D * C - B * E) / denom
        params(2) = (A * E - B * D) / denom
        params(3) = sum(sqrt((x - params(1)) ** 2 + (y - params(2)) ** 2)) / n
    end subroutine fit_circle


    subroutine fit_ellipse(x, y, n, params, success)
        !--------------------------------------------------------------------------------------------------------------
        !! Fitting ellipse in the set of points using direct least squares method described in paper
        !! Halir and Flusser 'NUMERICALLY STABLE DIRECT LEAST SQUARES FITTING OF ELLIPSES`
        !! https://autotrace.sourceforge.net/WSCG98.pdf
        !! LAPACK routines from `linalg` module of `fitfortlib` library are used.
        !--------------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        integer, intent(in)     :: n            !! Points count
        real(wp), intent(out)   :: params(:)    !! Ellipse params array [x0, y0, ap, bp, phi, a, b, c, d, f, g], where:
                                                !!  * x0, y0 are coordinates of the ellipse center
                                                !!  * ap, bp are the sizes of major and minor semi-axes of ellipse
                                                !!  * phi is counterclockwise angle between major axis and x-axis
                                                !!  * a, b, c, d, f, g coefficients of canonic equation
                                                !!    a * x ** 2 + b * x * y + c * y ** 2 + d * x + f * y + g == 0
                                                !! Must be a static array or a dynamic array allocated before
        logical, intent(out)    :: success      !! Fitting success
        !--------------------------------------------------------------------------------------------------------------
        real(wp) :: D1(n, 3), D2(n, 3), S1(3, 3), S2(3, 3), S3(3, 3), T(3, 3), S3I(3, 3), M(3, 3), S(3, 3), SI(3, 3)
        complex(wp) :: v(3), vr(3, 3), vl(3, 3)
        real(wp) :: con(3), coeffs(6), a, b, c, d, f, g, den, x0, y0, ap, bp, phi, num, fac, tmp
        integer :: nz
        logical :: width_gt_height

        D1(:, 1) = x ** 2
        D1(:, 2) = x * y
        D1(:, 3) = y ** 2
        D2(:, 1) = x
        D2(:, 2) = y
        D2(:, 3) = 1.0_wp
        S1 = matmul(transpose(D1), D1)
        S2 = matmul(transpose(D1), D2)
        S3 = matmul(transpose(D2), D2)
        success = .false.

        call inv(S3, S3I, success)
        if (.not. success) return

        T = matmul(-S3I, transpose(S2))
        M = S1 + matmul(S2, T)
        S = reshape([0, 0, 2, 0, -1, 0, 2, 0, 0], [3, 3])

        call inv(S, SI, success)
        if (.not. success) return

        M = matmul(SI, M)

        ! Solving eigenproblem
        call eigen(M, v, vr, vl, success)
        if (.not. success) return

        con = 4 * vr(1, :)%re * vr(3, :)%re - vr(2, :)%re ** 2
        nz = findloc(con > 0.0_wp, .true., dim=1)

        if (nz == 0.0_wp) then
            success = .false.
            return
        end if

        coeffs(1: 3) = vr(:, nz)
        coeffs(4: 6) = matmul(T, coeffs(1: 3))
        success  = .true.

        a = coeffs(1)
        b = coeffs(2) / 2.0_wp
        c = coeffs(3)
        d = coeffs(4) / 2.0_wp
        f = coeffs(5) / 2.0_wp
        g = coeffs(6)

        den = b ** 2 - a * c

        if (den >= 0) then
            success = .false.
            return
        end if

        ! The location of the ellipse centre.
        x0 = (c * d - b * f) / den
        y0 = (a * f - b * d) / den

        num = 2 * (a*f**2 + c*d**2 + g*b**2 - 2*b*d*f - a*c*g)
        fac = sqrt((a - c) ** 2 + 4 * b ** 2)

        ! The semi-major and semi-minor axis lengths (these are not sorted).
        ap = sqrt(num / den / (fac - a - c))
        bp = sqrt(num / den / (-fac - a - c))

        ! Sort the semi-major and semi-minor axis lengths but keep track of
        ! the original relative magnitudes of width and height.
        width_gt_height = .true.

        if (ap < bp) then
            width_gt_height = .false.
            tmp = ap
            ap = bp
            bp = tmp
        end if

        ! The angle of anticlockwise rotation of the major-axis from x-axis.
        if (b == 0) then
            if (a < c) then
                phi = 0.0_wp
            else
                phi = pi / 2.0_wp
            end if
        else
            phi = atan((2.0_wp * b) / (a - c)) / 2.0_wp
            if (a > c) phi = phi + pi / 2.0_wp
        end if

        if (.not. width_gt_height) then
            phi = phi + pi / 2.0_wp
        end if

        tmp = phi / pi
        phi = phi - int(tmp) * pi
        params = [x0, y0, ap, bp, phi, a, b, c, d, f, g]
        success = .true.
    end subroutine fit_ellipse

end module fitting