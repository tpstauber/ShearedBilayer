 module Routines

 implicit none
 
 integer, parameter :: dp = 4 ! double precision dp=8, single precision dp=4
 integer(dp), parameter :: mx=25_dp,my=9_dp
 integer(dp), parameter :: ndim=8_dp*(mx+1_dp)*(my+1_dp)
 integer(dp), parameter :: numI=6
 integer(dp), parameter :: nwx=3_dp,nwidth=8_dp
 integer(dp), parameter :: nlatt=(2*nwx)*nwidth/2_dp
  
 real(dp), parameter :: xi=100._dp/1.42_dp
 real(dp), parameter :: eps=6._dp
 real(dp), parameter :: tz = 0.282_dp/0.142_dp
 real(dp), parameter :: a1(2) = [sqrt(3.0_dp)*0.5_dp,1.5_dp]
 real(dp), parameter :: a2(2) = [-sqrt(3.0_dp)*0.5_dp,1.5_dp]

! general parameters
 real(dp), parameter :: pi = 4.0_dp*atan(1.0_dp)
 real(dp), parameter :: sq3 = sqrt(3.0_dp)
 real(dp), parameter :: vkd=4.0_dp*pi/3.0_dp

contains

!c!c!cC
!c!c!cC
!c!c!cC

subroutine latticeGeometry(t1,t2,g1,g2)

real(dp), intent(inout)    :: t1(2), t2(2)
real(dp), intent(inout)    :: g1(2), g2(2)

    t1 = [0._dp,3._dp*real(my+1,dp)]
    t2 = [sq3*real(mx+1,dp),0._dp]

    g1 = [0._dp,2._dp*pi/(3._dp*real(my+1,dp))]
    g2 = [2._dp*pi/(sq3*real(mx+1,dp)),0._dp]

end subroutine latticeGeometry

subroutine WignerSeitzRec(coord,t1,t2)

 real(dp), intent(in)    :: t1(2), t2(2)

 real(dp), intent(inout) :: coord(ndim,3)

 integer(dp) :: na1, nb1, na2, nb2, n1, n2, nind
 integer(dp) :: nj,mj,ik
 real(dp)    :: shifty,swch,u0x,u0y,upx,upy



      shifty = 1._dp/real(mx+1,dp)
      swch = 1._dp    

      u0x = 0._dp
      u0y = 1._dp

      upx = sq3/2._dp
      upy = 0.5_dp




! initialize running parameters

nind=0
na1=0
nb1=0
na2=0
nb2=0

      do nj = 0, mx
      do mj = 0, my

      na1 = na1 + 1
      nind = nind + 1

      coord(nind,1) = u0x - swch*shifty*nj*(a1(1) + a2(1)) &
    	           + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = u0y - swch*shifty*nj*(a1(2) + a2(2)) &
                   + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = 0.0


      na1 = na1 + 1
      nind = nind + 1

      coord(nind,1) = u0x + a1(1) - swch*shifty*nj*(a1(1) + a2(1)) &
                            + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = u0y + a1(2) - swch*shifty*nj*(a1(2) + a2(2)) &
                            + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = 0.0


      enddo
      enddo

      do nj = 0, mx
      do mj = 0, my

      nb1 = nb1 + 1
      nind = nind + 1

      coord(nind,1) = u0x + (a1(1) + a2(1))/3.0 - swch*shifty*nj*(a1(1) + a2(1)) &
                            + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = u0y + (a1(2) + a2(2))/3.0 - swch*shifty*nj*(a1(2) + a2(2)) &
                            + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = 0.0


      nb1 = nb1 + 1
      nind = nind + 1

      coord(nind,1) = upx - swch*shifty*nj*(a1(1) + a2(1)) &
                      + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = upy - swch*shifty*nj*(a1(2) + a2(2)) &
                      + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = 0.0


      enddo
      enddo





      do nj = 0, mx
      do mj = 0, my

      na2 = na2 + 1
      nind = nind + 1

      coord(nind,1) = u0x + shifty*nj*(a1(1) + a2(1)) & 
                       + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = u0y + shifty*nj*(a1(2) + a2(2)) &
                       + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = tz


      na2 = na2 + 1
      nind = nind + 1

      coord(nind,1) = u0x + a1(1) + shifty*nj*(a1(1) + a2(1)) &
                            + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = u0y + a1(2) + shifty*nj*(a1(2) + a2(2)) &
                            + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = tz


      enddo
      enddo

      do  nj = 0, mx
      do  mj = 0, my

      nb2 = nb2 + 1
      nind = nind + 1

      coord(nind,1) = u0x + (a1(1) + a2(1))/3.0 + shifty*nj*(a1(1) + a2(1)) &
                           + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = u0y + (a1(2) + a2(2))/3.0 + shifty*nj*(a1(2) + a2(2)) &
                           + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = tz


      nb2 = nb2 + 1
      nind = nind + 1

      coord(nind,1) = upx  + shifty*nj*(a1(1) + a2(1)) &
                            + nj*(a1(1) - a2(1)) + mj*(a1(1) + a2(1))
      coord(nind,2) = upy  + shifty*nj*(a1(2) + a2(2)) &
                            + nj*(a1(2) - a2(2)) + mj*(a1(2) + a2(2))
      coord(nind,3) = tz


      enddo
      enddo



      do ik =1, ndim

      if(coord(ik,2).GT.t1(2)) coord(ik,2) = coord(ik,2) - t1(2)
      if(coord(ik,2).LT.0._dp) coord(ik,2) = coord(ik,2) + t1(2)

      enddo

 

end subroutine WignerSeitzRec

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 

subroutine getDict(xk,yk)


  real(dp), intent(inout)    :: xk(nlatt),yk(nlatt)

  integer(dp) :: ik,jk,ncount


      ncount = 0_dp

      do ik = -nwx, nwx-1
      do jk = -nwidth, nwidth-1, 4


      ncount=ncount + 1

      xk(ncount) = real(ik,dp)
      yk(ncount) = real(jk,dp)



      enddo
      enddo


end subroutine getDict


subroutine getCoulomb(vcoul,coord,tn)


  real(dp), intent(in)    :: tn(-6:6,2)
  real(dp), intent(in) :: coord(ndim,3)
  real(dp), intent(inout)    :: vcoul(ndim,ndim,-6:6)

 integer(dp) :: i,j,ni
 real(dp)    :: ds2


       vcoul=0._dp
       
       do i = 1, ndim
      
      !$omp parallel do &
      !$omp private(j,ds2) &
      !$omp shared(i,coord,tn)   
      do j = 1,i-1

      ds2 = (coord(i,1)-coord(j,1))**2+(coord(i,2)-coord(j,2))**2+(coord(i,3)-coord(j,3))**2

      vcoul(i,j,0) = fv(ds2)
      
      enddo
      !$omp end parallel do
      
      
      !$omp parallel do &
      !$omp private(j,ds2) &
      !$omp shared(i,coord,tn)   
      do j = i+1, ndim

      ds2 = (coord(i,1)-coord(j,1))**2+(coord(i,2)-coord(j,2))**2+(coord(i,3)-coord(j,3))**2

      vcoul(i,j,0) = fv(ds2)
      
      enddo
      !$omp end parallel do
       
      enddo


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!	

       do ni = 1,6     

      do i = 1, ndim
      
      !$omp parallel do &
      !$omp private(j,ds2) &
      !$omp shared(i,coord,tn)   
      do j = 1, ndim

      ds2 = (tn(ni,1)+coord(i,1)-coord(j,1))**2+(tn(ni,2)+coord(i,2)-coord(j,2))**2+(coord(i,3)-coord(j,3))**2

      vcoul(i,j,ni) = fv(ds2)
      
      ds2 = (tn(-ni,1)+coord(i,1)-coord(j,1))**2+(tn(-ni,2)+coord(i,2)-coord(j,2))**2+(coord(i,3)-coord(j,3))**2

      vcoul(i,j,-ni) = fv(ds2)
      
      enddo
      !$omp end parallel do
       
      enddo

      enddo

      

end subroutine getCoulomb

subroutine getPhase(zPhase,tn,g1,g2,xk,yk)


  real(dp), intent(in)    :: g1(2),g2(2)
  real(dp), intent(in)    :: tn(-6:6,2),xk(nlatt),yk(nlatt)
  complex(dp), intent(inout)    :: zPhase(nlatt,nlatt,-6:6)

 integer(dp) :: ni,nump,numq
 real(dp)    :: px,py,qx,qy


      do ni = -6, 6

      do nump = 1, nlatt
      do numq = 1, nlatt


      px =  xk(nump)*g2(1)/real(2._dp*nwx,dp)
      py =  yk(nump)*g1(2)/real(2._dp*nwidth,dp)

      qx =  xk(numq)*g2(1)/real(2._dp*nwx,dp)
      qy =  yk(numq)*g1(2)/real(2._dp*nwidth,dp)


      zPhase(nump,numq,ni)=exp(-cmplx(0._dp,((px-qx)*tn(ni,1)+(py-qy)*tn(ni,2)))*0.5_dp)


      enddo
      enddo

      enddo

end subroutine getPhase



!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

subroutine MatrixCoulomb(ztemp,zPhase,vCoul,z,a1,a2,b1,b2)

  integer(dp), intent(in)    :: a1,a2,b1,b2
  real(dp), intent(in)    :: vCoul(ndim,ndim,-6:6)
  complex(dp), intent(in) :: z(ndim,nlatt)
  complex(dp), intent(in)    :: zPhase(nlatt,nlatt,-6:6)
  complex(dp), intent(inout) :: ztemp

 integer(dp) :: i,j,ni,nn,mm
 

     ztemp=cmplx(0._dp,0._dp,dp)
      
      !zCoul(a1,b1,a2,b2)-zCoul(b1,a1,a2,b2)
  
      !$omp parallel do &
      !$omp private(ni,nn,mm) &
      !$omp shared(vCoul,z,zPhase) &
      !$omp shared(a1,a2,b1,b2) &
      !$omp reduction(+:ztemp)
      do ni = -6, 6
      do nn = 1, ndim
      do mm = 1, ndim

      ztemp = ztemp + vCoul(nn,mm,ni)*conjg(z(nn,a1))*conjg(z(mm,b1))*z(nn,a2)*z(mm,b2) &
             *zPhase(a1,a2,ni)*zPhase(b2,b1,ni)
ztemp = ztemp - vCoul(nn,mm,ni)*conjg(z(nn,b1))*conjg(z(mm,a1))*z(nn,a2)*z(mm,b2) &
*zPhase(b1,a2,ni)*zPhase(b2,a1,ni)
 
      
      enddo
      enddo
      enddo
      !$omp end parallel do


end subroutine MatrixCoulomb

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pure function fv(r)
real(dp)   , intent(in)    :: r
real(dp) :: fv

integer(dp) n


fv=0._dp

if(r.NE.0)then

if(r.LT.xi/3._dp)then

do n=-10,10

fv=fv+(-1._dp)**n/sqrt((r/xi)**2._dp+real(n,dp)**2._dp)

enddo

fv=fv/xi

else 

fv=2.0_dp*sqrt(2.0_dp)/sqrt(r/xi)*exp(-pi*r/xi)/xi

endif

else
fv=0.0_dp
endif

return
end function fv

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


end module Routines
