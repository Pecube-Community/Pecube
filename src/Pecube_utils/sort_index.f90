
! ---------------------------------------------------------------------------------

subroutine sort_index(arr, indices, nstep, order)
        double precision :: arr(nstep)
        double precision :: sorted_arr(nstep)
        integer, intent(out) :: indices(nstep)
        double precision :: temp_val
        integer :: i, j, temp_idx, n, order

        ! Initiate variables
        n = size(arr)
        sorted_arr = arr
        indices = [(i, i=1, n)]

        ! sort array
        if (order.eq.0) then !'ascendant order'
            do i = 1, n-1
            do j = i+1, n
                if (sorted_arr(i) < sorted_arr(j)) then
                    ! sort values
                    temp_val = sorted_arr(i)
                    sorted_arr(i) = sorted_arr(j)
                    sorted_arr(j) = temp_val

                    ! sort corresponding indices
                    temp_idx = indices(i)
                    indices(i) = indices(j)
                    indices(j) = temp_idx
                end if
            end do
        end do
        else !Descendant order
            do i = 1, n-1
                do j = i+1, n
                    if (sorted_arr(i) > sorted_arr(j)) then
                        ! sort values
                        temp_val = sorted_arr(i)
                        sorted_arr(i) = sorted_arr(j)
                        sorted_arr(j) = temp_val

                        ! sort corresponding indices
                        temp_idx = indices(i)
                        indices(i) = indices(j)
                        indices(j) = temp_idx
                    end if
                end do
            end do
        endif
        
        arr = sorted_arr

    end subroutine sort_index
