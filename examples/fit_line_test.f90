program fit_line_test
    use constants
    use random
    use fitting
    use fitting_ransac
    use generators
    use plotting

    implicit none

    integer, parameter  :: n = 50                       ! Number of points
    real(wp), parameter :: outlier_prob = 0.25_wp       ! Outliers probability in generated test data
    real(wp), parameter :: threshold = 0.33_wp          ! Residual threshold for RANSAC

    real(wp) :: x(n), y(n), xo(n), yo(n), xf(n), yf(n), xr(n), yr(n), params(2), params_ransac(2)
    real(wp) :: a, b, ao, bo, x1, x2, t1, t2
    integer :: i
    logical :: success, inliers(n)

    ! Inliers params
    a = rand_float(-1.0_wp, 1.0_wp)
    b = rand_float(-1.0_wp, 1.0_wp)

    ! outliers params
    ao = rand_float(-1.0_wp, 1.0_wp)
    bo = rand_float(-1.0_wp, 1.0_wp)

    ! Generation of inliers and outliers points
    x1 = 0.0_wp
    x2 = 5.0_wp
    call get_line([b, a], x1, x2, n, x, y)
    call get_line([bo, ao], x1, x2, n, xo, yo)

    ! Adding noice and outlier
    do i = 1, n
        ! Noice with normal distribution
        y(i) = y(i) + rand_normal(0.0_wp, 0.15_wp)
        yo(i) = yo(i) + rand_normal(0.0_wp, 0.15_wp)
        ! Replacing a point with an outlier with some probability
        if (rand_float(0.0_wp, 1.0_wp) < outlier_prob) y(i) = yo(i)
    end do

    ! Fitting line
    call fit_line(x, y, n, params, success)
    call get_line(params, x1, x2, n, xf, yf)

    ! Fitting line with RANSAC
    call cpu_time(t1)
    call fit_line_ransac(x, y, n, 2, threshold, 0.99_wp, params_ransac, inliers, success)
    call cpu_time(t2)
    print "('Computation time for RANSAC: ',F8.2,' ms')", (t2 - t1) * 1000

    call get_line(params_ransac, x1, x2, n, xr, yr)

    ! Resilt visualization with gnuplot
    call plot_fitting_results(x, y, xf, yf, xr, yr, "Fitting line")

end program fit_line_test