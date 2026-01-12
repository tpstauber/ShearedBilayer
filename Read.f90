! gfortran -lm bilayer LapackRoutines.f90 Hamiltonian.f90 plotBands.f90 -llapack -lblas

! ifort -qopenmp -o test LapackRoutines.f90 Hamiltonian.f90 plotBands.f90 -qmkl -lpthread -lm

! see: https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html


program readEV

 use omp_lib
 use Routines

 implicit none
 
 character(250) :: filename
 character(220) :: parameters

 integer(dp) :: n,ne,nsum,ik,jk
 integer(dp) :: na1,na2,nb1,nb2,nas,nbs

 
 real(dp) :: t1(2), t2(2),tn(-6:6,2) 
 real(dp) :: g1(2), g2(2),gn(-6:6,2)

 real(dp) :: vRe,vIm,E0,sum

 complex(dp) :: ztemp

 real(dp), allocatable    :: coord(:,:)
 integer(dp), allocatable :: nC2(:)
 integer(dp), allocatable :: npointsBack(:,:)
 real(dp), allocatable :: xk(:,:),yk(:,:)
 real(dp), allocatable :: vcoul(:,:,:)
 complex(dp), allocatable :: z(:,:,:)
 complex(dp), allocatable :: zPhase(:,:,:,:)
 real(dp), allocatable :: CoulDiag(:,:)
 real(dp), allocatable :: vEnergy(:)
 complex(dp), allocatable :: zCoul(:,:,:,:,:,:)
 


 !----------------------------------------------------------------------
 ! Allocate fields
 !----------------------------------------------------------------------

 allocate(coord(ndim,3))
 allocate(nC2(ndim))

 allocate(xk(nlatt,2),yk(nlatt,2))
 allocate(z(ndim,nlatt,2))
 allocate(vcoul(ndim,ndim,-6:6))
 allocate(zPhase(nlatt,nlatt,2,-6:6))
 allocate(zCoul(nlatt,nlatt,nlatt,nlatt,2,2))
 allocate(vEnergy(nlatt))



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!! Set geometry 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


 call latticeGeometry(t1,t2,g1,g2)

 tn(0,:)=0._dp
 tn(1,:)=t1
 tn(2,:)=2._dp*t1
 tn(3,:)=t2
 tn(4,:)=t1+t2
 tn(5,:)=t1-t2
 tn(6,:)=2._dp*t2

 tn(-1,:)=-tn(1,:)
 tn(-2,:)=-tn(2,:)
 tn(-3,:)=-tn(3,:)
 tn(-4,:)=-tn(4,:)
 tn(-5,:)=-tn(5,:)
 tn(-6,:)=-tn(6,:)

 gn(0,:)=0._dp
 gn(1,:)=g1
 gn(2,:)=2._dp*g1
 gn(3,:)=g2
 gn(4,:)=g1+g2
 gn(5,:)=g1-g2
 gn(6,:)=2._dp*g2

 gn(-1,:)=-gn(1,:)
 gn(-2,:)=-gn(2,:)
 gn(-3,:)=-gn(3,:)
 gn(-4,:)=-gn(4,:)
 gn(-5,:)=-gn(5,:)
 gn(-6,:)=-gn(6,:)

call WignerSeitzRec(coord,nC2,t1,t2)

do ne = 1, ndim/2
write(10,*) coord(ne,1),coord(ne,2)
enddo
do ne = ndim/2+1,ndim
write(11,*) coord(ne,1),coord(ne,2)
enddo


sum=0._dp
do ne = 1, ndim/2
sum=sum+coord(ne,1)
enddo
sum=sum/real(ndim/2)
!write(*,*) sum
sum=0._dp
do ne = ndim/2+1,ndim
sum=sum+coord(ne,1)
enddo
sum=sum/real(ndim/2)
!write(*,*) sum

sum=0._dp
do ne = 1, ndim/2
sum=sum+coord(ne,2)
enddo
sum=sum/real(ndim/2)
!write(*,*) sum
sum=0._dp
do ne = ndim/2+1,ndim
sum=sum+coord(ne,2)
enddo
sum=sum/real(ndim/2)
!write(*,*) sum

do ne = 1, ndim/2
write(16,*) coord(nC2(ne),1),coord(nC2(ne),2)
enddo
do ne = ndim/2+1,ndim
write(17,*) coord(nC2(ne),1),coord(nC2(ne),2)
enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! read !!!!!!!

      write(*,*) 'Read data'

      OPEN(7,STATUS='UNKNOWN',FILE='ei4sb1p12l96pt002cU4.dat')
      OPEN(8,STATUS='UNKNOWN',FILE='eval4sb1p12l96pt002cU4.dat')
      


      nsum = 0

      do ik = -nwx, nwx
      do jk = -nwidth, nwidth

      !!!!!!!!!!!!!
      !!!!! Reduce number of k-points to make diagonalization easier
      !!!!!!!!!!!!!
      if(FLOAT(IABS(jk)/nSpacing).EQ.FLOAT(IABS(jk))/real(nSpacing).AND.ik.LT.nwx.AND.jk.LT.nwidth) then
      READ(8,*) E0
      nsum=nsum+1
      vEnergy(nsum) = E0
      !write(*,*) nsum
      !write(*,*) ik,jk
      !write(*,*) E0
      endif

      do ne = 1, ndim

      READ(7,*) vRe,vIm
      
      
      if(FLOAT(IABS(jk)/nSpacing).EQ.FLOAT(IABS(jk))/real(nSpacing).AND.ik.LT.nwx.AND.jk.LT.nwidth) then
      z(ne,nsum,1) = cmplx(vRe,vIm)
      z(nC2(ne),nsum,2) = cmplx(vRe,vIm)
   
      endif

      enddo


      enddo
      enddo

      WRITE(6,*) ('NUMBER OF POINTS'), nsum


      CLOSE(7)
      CLOSE(8)



      WRITE(6,*) ('FINISH READING')

    write(*,*) 'Get Coulomb'

    call getDict(xk,yk)

    call getCoulomb(vcoul,coord,tn)

    call getPhase(zPhase,tn,g1,g2,xk,yk)

    ! Get Coulomb-Matrix element for quantum numbers na1,na2,nb1,nb2

    na1=1
    na2=5
    nb1=3
    nb2=2

    nas=2
    nbs=1

    call MatrixCoulomb(ztemp,zPhase,vcoul,z,na1,na2,nb1,nb2,nas,nbs)

    write(*,*) ztemp
      
end program readEV

 