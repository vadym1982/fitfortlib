module plotting
    use constants
    implicit none

contains

    subroutine plot_fitting_results(x, y, xf, yf, xr, yr, title)
        !--------------------------------------------------------------------------------------------------------------
        !! Plot results of fitting using `gnuplot`.
        !--------------------------------------------------------------------------------------------------------------
        real(wp), intent(in)        :: x(:), y(:)       !! Points for fitting
        real(wp), intent(in)        :: xf(:), yf(:)     !! Results of fitting
        real(wp), intent(in)        :: xr(:), yr(:)     !! Results of RANSAC fitting
        character(*), intent(in)    :: title            !! Chart title
        !--------------------------------------------------------------------------------------------------------------
        integer :: n, i
        open(99, file="plot.plt", action="write")

        ! Creation of the plot file
        write(99, "(A,A,A)") 'set title "', title, '"'
        write(99, "(A)") 'set grid'
        write(99, "(A)") 'set xlabel "x"'
        write(99, "(A)") 'set ylabel "y"'
        write(99, "(A)") 'set terminal wxt size 640, 640'
        write(99, "(A)") 'set size ratio -1'

        write(99, "(A,',',A,','A)") &
                'plot "points.txt" using 1:2 with points title "Data"', &
                '"fitting.txt" using 1:2 with lines title "fitting"', &
                '"ransac.txt" using 1:2 with lines title "RANSAC"'

        close(99)

        ! Creation of the data file

        n = size(x, dim=1)
        open(99, file="points.txt", action="write")
        do i = 1, n
            write(99, "(2F10.5)") x(i), y(i)
        end do
        close(99)

        n = size(xf, dim=1)
        open(99, file="fitting.txt", action="write")
        do i = 1, n
            write(99, "(2F10.5)") xf(i), yf(i)
        end do
        close(99)

        n = size(xr, dim=1)
        open(99, file="ransac.txt", action="write")
        do i = 1, n
            write(99, "(2F10.5)") xr(i), yr(i)
        end do
        close(99)

        ! Execute command for `gnuplot`
        call execute_command_line("gnuplot -p plot.plt")
    end subroutine plot_fitting_results

end module plotting
