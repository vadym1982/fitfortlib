module generators
    use constants
    use random, only: rand_float, rand_normal

contains

    subroutine get_line(params, x1, x2, n, x, y)
        !--------------------------------------------------------------------------------------------------------------
        !! Get points for line with specified parameters
        !--------------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: params(:)        !! Parameters of line y = params(1) + params(2) * x
        real(wp), intent(in)    :: x1, x2           !! x-range
        integer, intent(in)     :: n                !! Number of points
        real(wp), intent(out)   :: x(n), y(n)       !! Generated points
        !--------------------------------------------------------------------------------------------------------------
        real(wp) :: h
        integer :: i

        h = (x2 - x1) / (n - 1)

        do i = 1, n
            x(i) = x1 + h * (i - 1)
            y(i) = params(1) + params(2) * x(i)
        end do
    end subroutine get_line


    subroutine get_line2d(params, t1, t2, n, x, y)
        !--------------------------------------------------------------------------------------------------------------
        !! Get points for line2d with specified parameters
        !--------------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: params(:)        !! Parameters of line2d: param(1) = theta, param(2) = rho.
                                                    !! See `fit_line2d` from `src/fitting.f90`
        real(wp), intent(in)    :: t1, t2           !! Range of coordinate along the tangent vector with 0 value at
                                                    !! projection of point (0, 0) to line
        integer, intent(in)     :: n                !! Number of points
        real(wp), intent(out)   :: x(n), y(n)       !! Generated points
        !--------------------------------------------------------------------------------------------------------------
        real(wp) :: tx, ty, x0, y0, t, h
        integer :: i

        tx = -sin(params(1))
        ty = cos(params(1))
        x0 = params(2) * ty
        y0 = -params(2) * tx
        h = (t2 - t1) / (n - 1)

        do i = 1, n
            t = t1 + h * (i - 1)
            x(i) = x0 + tx * t
            y(i) = y0 + ty * t
        end do
    end subroutine get_line2d


    subroutine get_circle(params, phi1, phi2, n, x, y)
        !--------------------------------------------------------------------------------------------------------------
        !! Get points for circle with specified parameters
        !--------------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: params(:)        !! Parameters of circle param(1) = x0, param(2) = y0. raram(3) = r
                                                    !! See `fit_circle` from `src/fitting.f90`
        real(wp), intent(in)    :: phi1, phi2       !! start and end angles
        integer, intent(in)     :: n                !! Number of points
        real(wp), intent(out)   :: x(n), y(n)       !! Generated points
        !--------------------------------------------------------------------------------------------------------------
        real(wp) :: phi, h
        integer :: i

        h = (phi2 - phi1) / (n - 1)

        do i = 1, n
            phi = phi1 + h * (i - 1)
            x(i) = params(1) + params(3) * cos(phi)
            y(i) = params(1) + params(3) * sin(phi)
        end do
    end subroutine get_circle


    subroutine get_ellipse(params, phi1, phi2, n, x, y)
        !--------------------------------------------------------------------------------------------------------------
        !! Get points for ellipse with specified parameters
        !--------------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: params(:)        !! Parameters of circle param(1) = x0, param(2) = y0.
                                                    !! raram(3) = a, param(4) = b, param(5) = phi.
                                                    !! See `fit_ellipse` from `src/fitting.f90`
        real(wp), intent(in)    :: phi1, phi2       !! start and end angles
        integer, intent(in)     :: n                !! Number of points
        real(wp), intent(out)   :: x(n), y(n)       !! Generated points
        !--------------------------------------------------------------------------------------------------------------
        real(wp) :: phi, h, x0, y0, a, b, theta
        integer :: i

        h = (phi2 - phi1) / (n - 1)
        x0 = params(1); y0 = params(2); a = params(3); b = params(4); theta = params(5)

        a11 = a * cos(theta);     a12 = -b * sin(theta)
        a21 = a * sin(theta);     a22 = b * cos(theta)

        do i = 1, n
            phi = phi1 + h * (i - 1)
            c = cos(phi)
            s = sin(phi)
            x(i) = x0 + a11 * c + a12 * s
            y(i) = y0 + a21 * c + a22 * s
        end do
    end subroutine get_ellipse

end module generators