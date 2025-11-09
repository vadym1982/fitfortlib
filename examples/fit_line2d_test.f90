program fit_line_test
    use constants
    use random
    use fitting
    use fitting_ransac
    use estimators
    use generators
    use plotting

    implicit none

    integer, parameter  :: n = 50                       ! Number of points
    real(wp), parameter :: outlier_prob = 0.25_wp       ! Outliers probability in generated test data
    real(wp), parameter :: threshold = 0.33_wp          ! Residual threshold for RANSAC

    real(wp) :: x(n), y(n), xo(n), yo(n), xf(n), yf(n), xr(n), yr(n), weights(n), params(2), params_ransac(2), res(n)
    real(wp) :: rho, theta, rho_o, theta_o, t1, t2, tau1, tau2
    integer :: i
    logical :: success, inliers(n)

    ! Inliers params
    rho = rand_float(0.0_wp, 3.0_wp)
    theta = rand_float(-pi, pi)

    ! outliers params
    rho_o = rand_float(0.0_wp, 3.0_wp)
    theta_o = rand_float(0.0_wp, pi)

    ! Generation of inliers and outliers points
    t1 = -5.0_wp
    t2 = 5.0_wp
    call get_line2d([theta, rho], t1, t2, n, x, y)
    call get_line2d([theta_o, rho_o], t1, t2, n, xo, yo)

    ! Adding noice and outlier
    do i = 1, n
        ! Noice with normal distribution
        x(i) = x(i) + rand_normal(0.0_wp, 0.15_wp)
        y(i) = y(i) + rand_normal(0.0_wp, 0.15_wp)
        xo(i) = xo(i) + rand_normal(0.0_wp, 0.15_wp)
        yo(i) = yo(i) + rand_normal(0.0_wp, 0.15_wp)

        ! Replacing a point with an outlier with some probability
        if (rand_float(0.0_wp, 1.0_wp) < outlier_prob) then
            x(i) = xo(i)
            y(i) = yo(i)
        end if
    end do

    ! Fitting line2d
    weights(:) = 1.0_wp
    call fit_line2d(x, y, weights, n, params, success)
    call get_line2d(params, -5.0_wp, 5.0_wp, n, xf, yf)

    call line2d_estimator(x, y, n, params, res)

    ! Fitting line2d with RANSAC
    call cpu_time(tau1)
    call fit_line2d_ransac(x, y, weights, n, 2, threshold, 0.99_wp, params_ransac, inliers, success)
    call cpu_time(tau2)
    print "('Computation time for RANSAC: ',F8.2,' ms')", (tau2 - tau1) * 1000

    call get_line2d(params_ransac, -5.0_wp, 5.0_wp, n, xr, yr)

    ! Resilt visualization with gnuplot
    call plot_fitting_results(x, y, xf, yf, xr, yr, "Fitting line")
end program fit_line_test