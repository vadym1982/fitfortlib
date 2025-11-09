program fit_line_test
    use constants
    use random
    use fitting
    use fitting_ransac
    use generators
    use plotting

    implicit none

    integer, parameter  :: n = 100                  ! Number of points
    real(wp), parameter :: outlier_prob = 0.2_wp    ! Outliers probability in generated test data
    real(wp), parameter :: threshold = 0.25_wp      ! Residual threshold for RANSAC

    real(wp) :: x(n), y(n), xo(n), yo(n), xf(n), yf(n), xr(n), yr(n), params(11), params_ransac(11), res(n)
    real(wp) :: x0, y0, a, b, theta, x0o, y0o, ao, bo, thetao, phi1, phi2, phi1o, phi2o, t1, t2
    integer :: i
    logical :: success, inliers(n)

    ! Inliers params
    x0 = rand_float(0.0_wp, 3.0_wp)
    y0 = rand_float(0.0_wp, 3.0_wp)
    a = rand_float(0.5_wp, 3.0_wp)
    b = rand_float(0.5_wp, 3.0_wp)
    theta = rand_float(0.0_wp, 2 * pi)

    ! outliers params
    x0o = rand_float(0.0_wp, 3.0_wp)
    y0o = rand_float(0.0_wp, 3.0_wp)
    ao = rand_float(0.5_wp, 3.0_wp)
    bo = rand_float(0.5_wp, 3.0_wp)
    thetao = rand_float(0.0_wp, 2 * pi)

    ! Generation of inliers and outliers points

    phi1 = rand_float(0 * pi / 180, 90 * pi / 180)
    phi2 = rand_float(270 * pi / 180, 360 * pi / 180)
    phi1o = rand_float(0 * pi / 180, 90 * pi / 180)
    phi2o = rand_float(270 * pi / 180, 360 * pi / 180)

    call get_ellipse([x0, y0, a, b, theta], phi1, phi2, n, x, y)
    call get_ellipse([x0o, y0o, ao, bo, thetao], phi1o, phi2o, n, xo, yo)

    ! Adding noice and outlier
    do i = 1, n
        ! Noice with normal distribution
        x(i) = x(i) + rand_normal(0.0_wp, 0.05_wp)
        y(i) = y(i) + rand_normal(0.0_wp, 0.05_wp)
        xo(i) = xo(i) + rand_normal(0.0_wp, 0.05_wp)
        yo(i) = yo(i) + rand_normal(0.0_wp, 0.05_wp)

        ! Replacing a point with an outlier with some probability
        if (rand_float(0.0_wp, 1.0_wp) < outlier_prob) then
            x(i) = xo(i)
            y(i) = yo(i)
        end if
    end do

    ! Fitting elipse
    call fit_ellipse(x, y, n, params, success)
    call get_ellipse(params, 0.0_wp, 2 * pi, n, xf, yf)

    ! Fitting circle with RANSAC
    call cpu_time(t1)
    call fit_ellipse_ransac(x, y, n, 5, threshold, 0.99_wp, params_ransac, inliers, success)
    call cpu_time(t2)
    print "('Computation time for RANSAC: ',F8.2,' ms')", (t2 - t1) * 1000

    call get_ellipse(params_ransac, 0.0_wp, 2 * pi, n, xr, yr)

    ! Resilt visualization with gnuplot
    call plot_fitting_results(x, y, xf, yf, xr, yr, "Fitting ellipse")
end program fit_line_test