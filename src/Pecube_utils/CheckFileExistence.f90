

!-----------------------------
subroutine CheckFileExistence(filename)
  character(len=*), intent(in) :: filename
  logical :: file_exists
  character(50) :: command

  inquire(file=filename, exist=file_exists)
  if (file_exists) then
    ! Windows system
    command = "del /Q "// filename
    status = system(command)
 endif
end subroutine CheckFileExistence
