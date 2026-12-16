      subroutine isostatic_rebound (previous_topo_isostasy,current_topo_isostasy,xsurf,ysurf,nsurf,rebound_isostasy,density_crust,density_mantle, &
                                    nx,ny,nxiso,nyiso,xstep,ystep,young,poisson,elastic_thickness)

      implicit none

      double precision previous_topo_isostasy(nsurf),current_topo_isostasy(nsurf),xsurf(nsurf),ysurf(nsurf),rebound_isostasy(nsurf)
      double precision,dimension(:,:),allocatable :: load
      double precision,dimension(:),allocatable :: workx,worky

      integer nsurf,nx,ny,nxiso,nyiso
      double precision density_crust,density_mantle,xstep,ystep,young,poisson,elastic_thickness
      double precision g,fact,xl,yl,pi,pixl,piyl,d,xk,fj,fi,tij
      integer nx1,ny1,i,j,ij,ii,jj

      allocate (load(nxiso,nyiso))
      allocate (workx(nxiso),worky(nyiso))

      g=9.81

! flexural isostasy

1     continue

      fact=density_crust*g*xstep*ystep
      xl=(nxiso-1)*xstep
      yl=(nyiso-1)*ystep
      pi=3.141592654
      pixl=pi/xl
      piyl=pi/yl
      d=young/12./(1.-poisson**2)*elastic_thickness**3
      xk=(density_mantle-density_crust)*g

      nx1=(nxiso-nx)/2
      ny1=(nyiso-ny)/2
      load=0.d0

        do j=1,ny
          do i=1,nx
          ij=(j-1)*nx+i
          ii=nx1+i-1
          jj=ny1+j-1
          if ((ii-1)*(ii-nxiso).gt.0 .or. (jj-1)*(jj-nyiso).gt.0) then
          print*,ii,jj,i,j,nx1,ny1
          stop 'error in isostatic_rebound '
          endif
          load(ii,jj)=(previous_topo_isostasy(ij)-current_topo_isostasy(ij))*1.e3*fact
          enddo
        enddo

        do j=1,nyiso
        workx=load(:,j)
        call sinft (workx,nxiso)
        load(:,j)=workx
        enddo

        do i=1,nxiso
        worky=load(i,:)
        call sinft (worky,nyiso)
        load(i,:)=worky
        enddo

      load=load*4./xl/yl

        do j=1,nyiso
        fj=(j*piyl)**2
          do i=1,nxiso
          fi=(i*pixl)**2
          tij=d/xk*(fi**2+2.*fi*fj+fj**2)+1.
          load(i,j)=load(i,j)/xk/tij
          enddo
        enddo

        do i=1,nxiso
        worky=load(i,:)
        call sinft (worky,nyiso)
        load(i,:)=worky
        enddo

        do j=1,nyiso
        workx=load(:,j)
        call sinft (workx,nxiso)
        load(:,j)=workx
        enddo

        do j=1,ny
          do i=1,nx
          ij=(j-1)*nx+i
          ii=nx1+i-1
          jj=ny1+j-1
          if ((ii-1)*(ii-nxiso).gt.0 .or. (jj-1)*(jj-nyiso).gt.0) then
          print*,ii,jj,i,j,nx1,ny1
          stop 'error in isostatic_rebound '
          endif
          rebound_isostasy(ij)=load(ii,jj)/1.e3
          enddo
        enddo

      deallocate (load)
      deallocate (workx,worky)

      return
      end
