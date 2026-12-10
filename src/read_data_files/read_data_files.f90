
!----------------------------

subroutine read_data_files (fnme, t, nx, ny, f, s)

! this routine reads in information from a data file named fnme
! are returns a table of characters, t, of size nx by ny, as well
! as a character arrays of station name (s(ny)) and field names (f(nx))

use read_string_module

implicit none

character*(*) :: fnme
character*100, dimension(:,:), allocatable :: t
character*100, dimension(:), allocatable :: f,s
integer :: nx,ny

character*100 :: name, field, field_name(1000), sample_name(1000)
integer :: locfield(1000), locsample(1000)
integer :: isample, jsample, nsample, nfield, i, j, iname
integer :: iftl, jftl, jftlp, ftld(20)
double precision ftl
character c1*1, c2*2
character*100, dimension(:,:), allocatable :: tp
character*100, dimension(:), allocatable :: fp

open (77, file=trim(fnme), status='old')

call find_string (77, 'SAMPLE', isample, jsample)

nsample = 0
  do j = 1, 1000
  name = read_string (77, isample, jsample + j)
  if (name.eq.'NotFound') goto 111
    if (trim(name).ne.'') then
    nsample = nsample + 1
    sample_name(nsample) = trim(name)
    locsample(nsample) = j
    endif
  enddo
111 continue

nfield = 0
  do i = 1, 1000
  field = read_string (77, isample+i, jsample)
  if (field.eq.'NotFound') goto 110
    if (field.ne.'') then
    nfield = nfield + 1
    field_name(nfield) = trim(field)
    locfield(nfield) = i
    endif
  enddo
110 continue

allocate (fp(nfield), s(nsample))
nx = nfield
ny = nsample
fp(1:nx) = field_name(1:nfield)
s(1:ny) = sample_name(1:nsample)

allocate (tp(nx,ny))
do i = 1, nfield
do j = 1, nsample
tp(i,j) = read_string(77, isample + locfield(i), jsample + locsample(j))
enddo
enddo

! change for fission track length measurements

call find_string (77, 'FTL', iftl, jftl)
  if (iftl.ne.0 .and. jftl.ne.0) then
    do i = 1, 20
    nfield = nfield + 1
      if (i.lt.10) then
      write (c1,'(i1)') i
      field_name(nfield) = 'TL'//c1
      else
      write (c2,'(i2)') i
      field_name(nfield) = 'TL'//c2
      endif
    enddo
  allocate (f(nfield),t(nfield,ny))
  f(1:nfield) = field_name(1:nfield)
  t(1:nx,1:ny) = tp(1:nx,1:ny)
  name=''
  jftlp = jftl
  ftld = 0
    do while (name.ne.'NotFound')
    jftlp = jftlp + 1
    name = read_string (77, isample, jftlp)
      if (trim(name).ne.''.and.trim(name).ne.'NotFound') then
! find the sample number to which the FTL distribution will be added
      iname = 1
        do while (trim(sample_name(iname)).ne.trim(name))
        iname = iname + 1
        enddo
      endif
    field = read_string(77, iftl, jftlp)
      if ((trim(field).eq.'NotFound'.or.trim(field).eq.'').and.sum(ftld).ne.0) then
      write (t(nx+1:nfield,iname),'(i10)') ftld
      ftld = 0
      endif
      if (trim(field).ne.'NotFound'.and.trim(field).ne.'') then
      read (field,*,err=998) ftl
      if (ftl*(ftl-20.d0).gt.0.d0) goto 997
      ftld(1+int(ftl)) = ftld(1+int(ftl)) + 1
      endif
    enddo
  nx = nfield
  else
  allocate (f(nx),t(nx,ny))
  f = fp
  t = tp
  endif

close (77)

return

998 continue
print*,'Error in reading fission track length in file '//trim(fnme)//' at line ',jftlp
stop 'Wrong format'

997 continue
print*,'Fission track length of ',ftl,' in '//trim(fnme)//' at line ',jftlp
print*,'ouside permissible bounds (0-20 micons)'
stop 'Change value'

end subroutine read_data_files
