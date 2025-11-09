module ransac_regressor
    !------------------------------------------------------------------------------------------------------------------
    !!  Implementation of basic RANSAC regression algorithm
    !------------------------------------------------------------------------------------------------------------------
    use constants
    use random
    use interfaces

    implicit none

contains

    subroutine ransac(reg, est, x, y, n, samples, threshold, prob, params, inliers, success)
        !----------------------------------------------------------------------------------------------------------
        !! Implementation of the RANSAC regression tools
        !----------------------------------------------------------------------------------------------------------
        implicit none
        procedure(regressor)    :: reg          !! Regressor subroutine with 'regressor' interface
        procedure(estimator)    :: est          !! Estimator subroutine with 'estimator' interface
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        integer, intent(in)     :: n            !! Number of points
        integer, intent(in)     :: samples      !! Size of sample for RANSAC algorithm
        real(wp), intent(in)    :: threshold    !! Residuals threshold
        real(wp), intent(in)    :: prob         !! Desired inliers finding probability
        real(wp), intent(out)   :: params(:)    !! Array of resulting model paramters
        logical, intent(out)    :: inliers(:)   !! Inliers mask
        logical, intent(out)    :: success      !! Regression success
        !----------------------------------------------------------------------------------------------------------
        integer :: inl, inl_max, iter, max_iter, p, j
        real(wp) :: min_err, err
        real(wp), allocatable :: res(:)
        integer, allocatable :: k(:)
        logical, allocatable :: best_mask(:)

        inl_max = 1
        iter = 0
        min_err = huge(min_err)
        allocate(res(n), k(samples), best_mask(n))

        do
            max_iter = abs(ceiling(log(1.0_wp - prob) / log(1.0_wp - (inl_max * 1.0_wp / n) ** samples))) * 10
            iter = iter + 1

            if ((iter > 1) .and. (iter > max_iter)) exit

            ! Selection of the random sample
            do j = 1, samples
                do while (.true.)
                    p = rand_int(1, n)
                    if (j == 1) then
                        exit
                    else if (.not. any(p == k(1: j - 1))) then
                        exit
                    end if
                end do
                k(j) = p
            end do

            ! Fit model on the random sample
            call reg(x(k), y(k), samples, params, success)

            if (.not. success) cycle

            ! Resuduals estimation
            call est(x, y, n, params, res)
            inliers = abs(res) <= threshold
            inl = count(inliers)

            if (inl < inl_max) cycle

            err = sum(abs(res), mask=inliers) * 1.0_wp / inl

            if ((inl == inl_max) .and. (err >= min_err)) cycle

            !! If the best solution found
            inl_max = inl
            min_err = err
            best_mask = inliers
        end do

        call reg(pack(x, mask=best_mask), pack(y, mask=best_mask), inl_max, params, success)
        inliers = best_mask
        deallocate(res, k, best_mask)
    end subroutine ransac


    subroutine weighted_ransac(reg, est, x, y, weights, n, samples, threshold, prob, params, inliers, success)
        !----------------------------------------------------------------------------------------------------------
        !! Implementation of the RANSAC regression tools
        !----------------------------------------------------------------------------------------------------------
        implicit none
        procedure(weighted_regressor)   :: reg          !! Regressor subroutine with 'weighted_regressor' interface
        procedure(estimator)            :: est          !! Estimator subroutine with 'estimator' interface
        real(wp), intent(in)            :: x(:), y(:)   !! Points coordinates
        real(wp), intent(in)            :: weights(:)   !! Points weights
        integer, intent(in)             :: n            !! Number of points
        integer, intent(in)             :: samples      !! Size of sample for RANSAC algorithm
        real(wp), intent(in)            :: threshold    !! Residuals threshold
        real(wp), intent(in)            :: prob         !! Desired inliers finding probability
        real(wp), intent(out)           :: params(:)    !! Array of resulting model paramters
        logical, intent(out)            :: inliers(:)   !! Inliers mask
        logical, intent(out)            :: success      !! Regression success
        !----------------------------------------------------------------------------------------------------------
        integer :: iter, max_iter, p, j
        real(wp) :: min_err, err, inl, inl_max
        real(wp), allocatable :: res(:)
        integer, allocatable :: k(:)
        logical, allocatable :: best_mask(:)

        inl_max = 0.0_wp
        iter = 0
        min_err = huge(min_err)
        allocate(res(n), k(samples), best_mask(n))

        do
            max_iter = abs(ceiling(log(1.0_wp - prob) / log(1.0_wp - (inl_max * 1.0_wp / n) ** samples))) * 10
            iter = iter + 1

            if ((iter > 1) .and. (iter > max_iter)) exit

            ! Selection of the random sample
            do j = 1, samples
                do while (.true.)
                    p = rand_int(1, n)
                    if (j == 1) then
                        exit
                    else if (.not. any(p == k(1: j - 1))) then
                        exit
                    end if
                end do
                k(j) = p
            end do

            ! Fit model on the random sample
            call reg(x(k), y(k), weights(k), samples, params, success)

            if (.not. success) cycle

            ! Resuduals estimation
            call est(x, y, n, params, res)
            inliers = abs(res) <= threshold
            inl = sum(weights, mask=inliers)

            if (inl < inl_max) cycle

            err = sum(abs(res), mask=inliers) * 1.0_wp / count(inliers)

            if ((inl == inl_max) .and. (err >= min_err)) cycle

            !! If the best solution found
            inl_max = inl
            min_err = err
            best_mask = inliers
        end do

        call reg( &
            pack(x, mask=best_mask), &
            pack(y, mask=best_mask), &
            pack(weights, best_mask), &
            count(best_mask), &
            params, &
            success &
        )

        inliers = best_mask
        deallocate(res, k, best_mask)
    end subroutine weighted_ransac

end module ransac_regressor