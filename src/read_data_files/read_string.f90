   
!----------------------------

function read_string (unit, istring, jstring) result (out)

! Returns the string located at location istring,jstring in a csv file
! istring is column number and jstring is line or row number

implicit none

integer, intent(in)  :: unit, istring, jstring
character(:), allocatable  :: out

character*10000 line
character*1 del
integer :: i, eof, start, end, comma

out='NotFound'

rewind (unit)
  do  i = 1, jstring
  read (unit, '(a)', iostat = eof) line
  if (eof.ne.0) return
  enddo

del = ','
start = 1

  do i = 1, istring-1
  comma = index(line(start:), del)
  if (comma.eq.0) return
  start = start + comma
  enddo
comma = index(line(start:), del)
out = ''
if (comma.eq.1) return
end  = start + comma - 2
if (end.lt.start) end = len(trim(line))

out = line(start:end)

end function read_string
