module interfaces
    use constants, only: wp

    implicit none

    interface
        subroutine regressor(x, y, n, params, success)
            !----------------------------------------------------------------------------------------------------------
            !! Interface for subroutine for fitting curve into the set of points in cartesian coordinate system
            !----------------------------------------------------------------------------------------------------------
            import wp
            real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
            integer, intent(in)     :: n            !! Points count
            real(wp), intent(out)   :: params(:)    !! Array of resulting model paramters
            logical, intent(out)    :: success      !! Fitting succes
        end subroutine regressor


        subroutine weighted_regressor(x, y, weights, n, params, success)
            !----------------------------------------------------------------------------------------------------------
            !! Interface for subroutine for fitting curve into the set of points in cartesian coordinate system
            !! taking into account points weights
            !----------------------------------------------------------------------------------------------------------
            import wp
            real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
            real(wp), intent(in)    :: weights(:)   !! Points weights
            integer, intent(in)     :: n            !! Points count
            real(wp), intent(out)   :: params(:)    !! Array of resulting model paramters
            logical, intent(out)    :: success      !! Fitting succes
        end subroutine weighted_regressor


        subroutine estimator(x, y, n, params, res)
            !----------------------------------------------------------------------------------------------------------
            !! Interface for subroutine for estimation fitting residuals
            !----------------------------------------------------------------------------------------------------------
            import wp
            real(wp), intent(in)    :: x(:), y(:)   !! Points coordinates
            real(wp), intent(in)    :: params(:)    !! Array of model paramters
            integer, intent(in)     :: n            !! Number of points
            real(wp), intent(out)   :: res(:)       !! Array of residuals
        end subroutine estimator
    end interface

end module interfaces