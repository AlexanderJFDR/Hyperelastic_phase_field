!**********************************************************************************************************
!
      module NumKind
!
!**********************************************************************************************************
        implicit none
        integer (kind(1)), parameter :: ikind = kind(1), 
     &                                  rkind = kind(0.D0), 
     &                                  lkind = kind(.true.)
!       
      end module Numkind
  
!**********************************************************************************************************

      subroutine umat(stress,statev,ddsdde,sse,spd,scd,
     &     			   prl,ddsddt,drplde,drpldt,
     &                 stran,dstran,time,dtime,temp,dtemp,predef,dpred,cmname,
     &                 ndi,nshr,ntens,nstatv,props,nprops,coords,drot,pnewdt,
     &                 celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,jstep,kinc)

        use NumKind
        implicit none

        ! variables passed in
        integer(ikind), intent (in    ) :: ndi, nshr, ntens, nstatv, nprops, 
     &    noel, npt, layer, kspt, kinc
		
        real(rkind), intent (in    ) :: prl, drpldt, dtime, temp, dtemp, pnewdt, celent
		
		real(rkind), intent (in    ) :: ddsddt(ntens), drplde(ntens), stran(ntens), 
     &    dstran(ntens), time(2), predef(1), dpred(1), props(nprops), coords(3),
     &    drot(3,3), dfgrd0(3,3), dfgrd1(3,3), jstep(4)
		
		character(len=8) :: cmname
  
        ! variables to be updated
		real(rkind), intent (in out) :: sse, spd, scd
        real(rkind), intent (in out) :: stress(ntens), statev(nstatv), ddsdde(ntens,ntens)
	
	    
        real(rkind):: C10, D1
		real(rkind):: trB, trC, detJ
        real(rkind):: B(3,3), C(3,3), Eye(3,3), StressTensor(3,3),
     &    Dijkl(3,3,3,3), Index1(6), Index2(6)
	 
        integer(ikind):: i, j, k, l
		
		C10 = props(1) ! First mechanical constant
	    D1  = props(2) ! Second mechanical constant
        
		Eye = 0.d0
		do i = 1, 3
          Eye(i,i) = 1.d0  ! Set diagonal elements to one
        end do
	
      ! Define jacobin of deformation gradient
	    detJ = dfgrd1(1,1) * dfgrd1(2,2) * dfgrd1(3,3)
     &	       - dfgrd1(1,2) * dfgrd1(2,1) * dfgrd1(3,3)
     &         + dfgrd1(1,2) * dfgrd1(2,3) * dfgrd1(3,1)
     &	       + dfgrd1(1,3) * dfgrd1(3,2) * dfgrd1(2,1)
     &	       - dfgrd1(1,3) * dfgrd1(3,1) * dfgrd1(2,2)
     &	       - dfgrd1(2,3) * dfgrd1(3,2) * dfgrd1(1,1)
       
	    B = matmul(dfgrd1, transpose(dfgrd1)) 
	    C = matmul(transpose(dfgrd1), dfgrd1) 
	    trB = B(1,1) + B(2,2) + B(3,3)
	    trC = C(1,1) + C(2,2) + C(3,3)
	
      ! Define Stress tensor 3*3
	    StressTensor = 2.d0*detJ**(-5.d0/3.d0)*C10*(B-trC/3.d0*Eye) + 2.d0*(detJ-1.d0)/D1*Eye
      
      ! Define Abaqus stress vector 6*1
	    stress(1) = StressTensor(1,1)
	    stress(2) = StressTensor(2,2)
	    stress(3) = StressTensor(3,3)
	    stress(4) = StressTensor(1,2)
	    stress(5) = StressTensor(1,3)
	    stress(6) = StressTensor(2,3)
	
      ! Define system jacobian 3*3*3*3 matrix 
        do i=1, NDI
		  do j=1, NDI
		    do k=1, NDI
			  do l=1, NDI
	            Dijkl(i,j,k,l) = (2.d0*C10/detJ)*((Eye(i,k)*B(j,l)
     &            +B(i,k)*Eye(j,l)+Eye(i,l)*B(j,k)+B(i,l)*Eye(j,k))*detJ**(-2.d0/3.d0)/2.d0
     &            -(2.d0/3.d0)*Eye(i,j)*B(k,l)*detJ**(-2.d0/3.d0)
     &            -(2.d0/3.d0)*B(i,j)*detJ**(-2.d0/3.d0)*Eye(k,l)
     &            +(2.d0/9.d0)*Eye(i,j)*Eye(k,l)*trB*detJ**(-2.d0/3.d0))
     &            +(2.d0/D1)*(2.d0*detJ-1.d0)*Eye(i,j)*Eye(k,l)
			  end do
		    end do
	      end do
        end do
	
      ! Define system jacobian 6*6 matrix or DDSDDE
	    Index1 = [1, 2, 3, 1, 1, 2]
	    Index2 = [1, 2, 3, 2, 3, 3]
	    do i=1, ntens
		  do j=1, ntens
		    ddsdde(i,j) = Dijkl(Index1(i),Index2(i),Index1(j),Index2(j))
		  end do
	    end do
	
        return
      end