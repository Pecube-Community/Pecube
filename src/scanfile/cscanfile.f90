

!------------------------------------------------------------------------------|

subroutine cscanfile (fnme, text, res, res_desc, ires, vocal, nb_inverted_parameters, range, par)

!------------------------------------------------------------------------------|
! subroutine to read the value of a character string parameter whose name 
! is stored in  text  from file fnme the result is stored in res and the flag 
! ires is set  to 1 if all went well. if vocal is set yo 1 the routine echoes its find to
! standard output
!------------------------------------------------------------------------------|
      
character*(*) fnme,text,res,res_desc
integer ires,vocal
integer,intent(inout)::nb_inverted_parameters
real*4,intent(inout)::range(2,1024),par(1024)

character line*256,record*256,cres0*256
integer ios

if (vocal.eq.4) then
write (*,*) text//' is '//trim(res_desc)
return
endif

ires=0
cres0=res
cres0=trim(adjustl(cres0))

open (7,file=fnme(1:len_trim(fnme)),status='old',iostat=ios) 
if (ios/=0) write(*,*) 'problem opening '//trim(fnme)//' in iscanfile'

111     continue

read (7,'(a)',end=112) line

ieq=scan(line,'=')
if (ieq/=0) then
   if (trim(adjustl(line(1:ieq-1))).eq.text(1:len_trim(text))) then
      nrec=len_trim(adjustl(line(ieq+1:len_trim(line))))
      record(1:nrec)=trim(adjustl(line(ieq+1:len_trim(line))))
      res=record(1:nrec)
        if (vocal.eq.1) then
        write (*,*) text//' - Value read is: '//record(1:nrec)
        elseif (vocal.eq.2) then
        write (*,*) text//' - Value read is: '//record(1:nrec)// &
        ' to replace default value : '//trim(cres0)
        elseif (vocal.eq.3) then
        write (*,*) text//' is '//trim(res_desc)//' - Value read is: '//record(1:nrec)// &
        ' to replace default value : '//trim(cres0)
        endif
      ires=1
   endif
end if

goto 111

112   close (7)

return
end subroutine cscanfile


!---------------------------------------------------------------------------
!---------------------------------------------------------------------------
