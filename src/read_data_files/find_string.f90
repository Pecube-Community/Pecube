
!-----------------------------

subroutine find_string (unit, word, iword, jword)

! Returns the position (istring, jstring) of a string from a csv file (unit=unit)
! jstring is line (row) number and istring is column number

use read_data_module

implicit none

character*(*) :: word
integer :: iword, jword, unit

character*1 del
character*10000 line
integer eof, pos, comma, start, end, ends

rewind (unit)

del = ','

eof = 0

jword=0

pos = 0

  do while (eof.ne.-1.and.pos.eq.0)
  read (unit, '(a)', iostat = eof) line
  jword = jword + 1
  pos = index (ucase(line), ucase(word))
    if (pos.ne.0) then
    comma = -1
    iword = 0
    end = pos - 1
    start = 1
      do while (comma.ne.0)
      comma = index(line(start:end), del)
      iword = iword + 1
      start = start + comma
      enddo
    ends = index(line(pos:), del)
      if (ends.eq.0) then
      ends = len_trim(line)
      else
      ends = pos + ends - 2
      endif
    if (ucase(line(start:ends)).eq.ucase(word)) return
    endif
  enddo

iword = 0
jword = 0

return

end subroutine find_string
