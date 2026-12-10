
!----------------------------
subroutine RemoveDirectory(directory_path)
  character(*), intent(in) :: directory_path
  logical :: success
  character(256) :: cmd
  integer :: exit_status

  ! Initialize the success variable to false
  success = .false.

  ! Construct the system command to remove the directory
  ! The exact command may vary depending on the operating system
  cmd = "rmdir /s /q " // trim(directory_path) // " 2>nul" ! Windows

  ! Execute the system command to remove the directory
  exit_status = system(cmd)

  ! Check the exit status to determine success
  if (exit_status == 0) then
    success = .true.
    !print*, 'Remove directory.'
  else
    success = .false.
  end if
end subroutine RemoveDirectory
