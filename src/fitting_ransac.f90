module fitting_ransac
    !------------------------------------------------------------------------------------------------------------------
    !! Routines for curve fitting with RANSAC
    !------------------------------------------------------------------------------------------------------------------
    use constants
    use fitting
    use estimators
    use ransac_regressor

    implicit none

contains

    subroutine fit_line_ransac(x, y, n, samples, threshold, prob, params, inliers, success)
        !----------------------------------------------------------------------------------------------------------
        !! Fiitting line with RANSAC algorithm
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        integer, intent(in)     :: n            !! Number of points
        integer, intent(in)     :: samples      !! Size of sample for RANSAC algorithm
        real(wp), intent(in)    :: threshold    !! Residuals threshold
        real(wp), intent(in)    :: prob         !! Desired inliers finding probability
        real(wp), intent(out)   :: params(:)    !! Array of resulting model paramters
        logical, intent(out)    :: inliers(:)   !! Inliers mask
        logical, intent(out)    :: success      !! Regression success
        !----------------------------------------------------------------------------------------------------------

        call ransac(fit_line, line_estimator, x, y, n, samples, threshold, prob, params, inliers, success)
    end subroutine fit_line_ransac


    subroutine fit_circle_ransac(x, y, n, samples, threshold, prob, params, inliers, success)
        !----------------------------------------------------------------------------------------------------------
        !! Fiitting circle with RANSAC algorithm
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        integer, intent(in)     :: n            !! Number of points
        integer, intent(in)     :: samples      !! Size of sample for RANSAC algorithm
        real(wp), intent(in)    :: threshold    !! Residuals threshold
        real(wp), intent(in)    :: prob         !! Desired inliers finding probability
        real(wp), intent(out)   :: params(:)    !! Array of resulting model paramters
        logical, intent(out)    :: inliers(:)   !! Inliers mask
        logical, intent(out)    :: success      !! Regression success
        !-----------------------------------------------------------------------------------
        !----------------------------------------------------------------------------------------------------------

        call ransac(fit_circle, circle_estimator, x, y, n, samples, threshold, prob, params, inliers, success)
    end subroutine fit_circle_ransac


    subroutine fit_line2d_ransac(x, y, weights, n, samples, threshold, prob, params, inliers, success)
        !----------------------------------------------------------------------------------------------------------
        !! Fiitting line2d with RANSAC algorithm
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
        real(wp), intent(in)    :: weights(:)   !! Points weights
        integer, intent(in)     :: n            !! Number of points
        integer, intent(in)     :: samples      !! Size of sample for RANSAC algorithm
        real(wp), intent(in)    :: threshold    !! Residuals threshold
        real(wp), intent(in)    :: prob         !! Desired inliers finding probability
        real(wp), intent(out)   :: params(:)    !! Array of resulting model paramters
        logical, intent(out)    :: inliers(:)   !! Inliers mask
        logical, intent(out)    :: success      !! Regression success
        !-----------------------------------------------------------------------------------

        call weighted_ransac(fit_line2d, line2d_estimator, x, y, weights, &
                n, samples, threshold, prob, params, inliers, success)
    end subroutine fit_line2d_ransac


    subroutine fit_ellipse_ransac(x, y, n, samples, threshold, prob, params, inliers, success)
        !----------------------------------------------------------------------------------------------------------
        !! Fiitting circle with RANSAC algorithm
        !----------------------------------------------------------------------------------------------------------
        implicit none
        real(kind=8), intent(in), dimension(:)      :: x, y         !! Points coordinates
        integer, intent(in)                         :: n            !! Number of points
        integer, intent(in)                         :: samples      !! Size of sample for RANSAC algorithm
        real(kind=8), intent(in)                    :: threshold    !! Residuals threshold
        real(kind=8), intent(in)                    :: prob         !! Desired inliers finding probability
        real(kind=8), intent(out), dimension(:)     :: params       !! Array of resulting model paramters
        logical, intent(out), dimension(:)          :: inliers      !! Inliers mask
        logical, intent(out)                        :: success      !! Regression success
        !----------------------------------------------------------------------------------------------------------
        call ransac(fit_ellipse, ellipse_estimator, x, y, n, samples, threshold, prob, params, inliers, success)
    end subroutine fit_ellipse_ransac

end module fitting_ransac