module estimators
    !------------------------------------------------------------------------------------------------------------------
    !! Routines for callculate fitiing residuals for parameters obtained by routines from `fitting.f90`
    !------------------------------------------------------------------------------------------------------------------
    use constants
    use fitutils

    implicit none

    integer, parameter :: eps = epsilon(1.0_wp)

contains

    subroutine line_estimator(x, y, n, params, res)
        !----------------------------------------------------------------------------------------------------------
        !! Estimation of the linear model resuduals
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        real(wp), intent(in)    :: params(:)    !! Array of line paramters. See `fitting.f90`
        integer, intent(in)     :: n            !! Number of points
        real(wp), intent(out)   :: res(:)       !! Array of residuals (-inf < res < inf)
        !----------------------------------------------------------------------------------------------------------
        res = y - (params(1) + params(2) * x)
    end subroutine line_estimator


    subroutine line2d_estimator(x, y, n, params, res)
        !----------------------------------------------------------------------------------------------------------
        !! Estimation of the line2d resuduals as a distances from points to line
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        real(wp), intent(in)    :: params(:)    !! Array of line2в paramters. See `fitting.f90`
        integer, intent(in)     :: n            !! Number of points
        real(wp), intent(out)   :: res(:)       !! Array of residuals (-inf < res < inf)
        !----------------------------------------------------------------------------------------------------------
        real(wp) :: a, b, c

        a = cos(params(1))
        b = sin(params(1))
        c = -params(2)
        res = abs(a * x + b * y + c) / sqrt(a ** 2 + b ** 2)
    end subroutine line2d_estimator


    subroutine circle_estimator(x, y, n, params, res)
        !----------------------------------------------------------------------------------------------------------
        !! Estimation of the circle model resuduals
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        real(wp), intent(in)    :: params(:)    !! Array of circle paramters. See `fitting.f90`
        integer, intent(in)     :: n            !! Number of points
        real(wp), intent(out)   :: res(:)       !! Array of residuals (-inf < res < inf)
        !----------------------------------------------------------------------------------------------------------
        real(wp) :: x0, y0, r

        x0 = params(1)
        y0 = params(2)
        r = params(3)
        res = sqrt((x - x0) ** 2 + (y - y0) ** 2) - r
    end subroutine circle_estimator


    subroutine ellipse_estimator(x, y, n, params, res)
        !----------------------------------------------------------------------------------------------------------
        !! Estimation of the circle model resuduals
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        real(wp), intent(in)    :: params(:)    !! Array of ellipse paramters. See `fitting.f90`
        integer, intent(in)     :: n            !! Number of points
        real(wp), intent(out)   :: res(:)       !! Array of residuals (-inf < res < inf)
        !----------------------------------------------------------------------------------------------------------
        real(wp) :: x0, y0, a, b, phi
        real(wp), allocatable :: x1(:), y1(:), x2(:), y2(:), denom(:)
        integer :: i

        x0 = params(1)
        y0 = params(2)
        a = params(3)
        b = params(4)
        phi = params(5)

        x1 = x - x0
        y1 = y - y0
        allocate(x2(n), y2(n))
        call rotate(x1, y1, -phi, x2, y2)
        x1 = x2
        y1 = y2

        denom = sqrt((a * y1) ** 2 + (b * x1) ** 2)

        where (denom > eps)
            x2 = a * b * x1 / denom
            y2 = a * b * y1 / denom
        else where
            x2 = 0.0_wp
            y2 = b
        end where

        res = sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2)
    end subroutine ellipse_estimator

end module estimators