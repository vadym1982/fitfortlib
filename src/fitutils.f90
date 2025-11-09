module fitutils
    use constants

contains

    subroutine rotate(x, y, phi, x1, y1)
        !----------------------------------------------------------------------------------------------------------
        !! Rotate points with coordinates x, y on tha angle phi
        !----------------------------------------------------------------------------------------------------------
        real(wp), intent(in)    :: x(:), y(:)       !! Points coordinates
        real(wp), intent(in)    :: phi              !! Rotation angle
        real(wp), intent(out)   :: x1(:), y1(:)     !! Rotated points coordinates
        !----------------------------------------------------------------------------------------------------------
        real(wp) :: c, s
        c = cos(phi)
        s = sin(phi)
        x1 = c * x - s * y
        y1 = s * x + c * y
    end subroutine rotate

end module fitutils