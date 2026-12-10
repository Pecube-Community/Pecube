! This file gather several subroutines useful for Pecube
! author: Maxime Bernard
! date: 17/10/2023

!--------------------------------------
subroutine GetOperatingSystem(is_unix)
  logical, intent(out) :: is_unix
  character(256) :: os_name
  integer :: status
  character(256) :: temp_os_name

  ! Get the value of the "OS" environment variable
  call get_environment_variable('OS', os_name, status)
  temp_os_name = os_name
  
  ! Check the value of the "OS" environment variable
  if (status == 0) then
    ! Convert the OS name to uppercase for case-insensitive comparison
    do i=1, len_trim(temp_os_name)
        temp_os_name(i:i) = char(ichar(temp_os_name(i:i), kind=1), kind=1)
    enddo
    ! Check if it's Windows or Unix
    if (index(temp_os_name, 'WINDOWS') > 0) then
      is_unix = .false.
      !print *, "OS system: Windows."
    else
      is_unix = .true.
      !print *, "OS system: Unix."
    end if
  else
    !print *, "Unable to determine the operating system. Assume Windows"
    is_unix = .false.
  end if
end subroutine GetOperatingSystem
