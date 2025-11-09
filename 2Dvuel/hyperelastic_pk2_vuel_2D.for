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
!
      module ModelParam
!
!**********************************************************************************************************
        use NumKind
        implicit none

        ! Constants

        ! Flag of initilization
        logical (lkind) :: bInitialized = .false.

        ! Tolerance
        real    (rkind), parameter :: TOL = 1.0d-8 
        ! number of guass points
        integer (ikind), parameter :: ngp = 2
        
        ! geometric function parameter
        real(rkind), parameter :: c0 = 8.d0/3.d0
		
		! user defined variables
		integer (ikind), parameter :: NodeNum = 149414, NumEle=149216
        real(rkind), save :: allS11(NumEle), allS22(NumEle), allS12(NumEle), allEn(NumEle), allD(NumEle)
        
        ! 
        real(rkind) :: mu, et, Gf, lb, rho, time_step      
        real(rkind) :: gp(ngp), gw(ngp)
        real(rkind) :: QQ(12,12) 

        !
        contains

        !===================================
          subroutine Initialize(props, nprops, istype)
        !===================================

            integer (ikind), intent (in) :: nprops, istype
            real    (rkind), intent (in) :: props(nprops)

            !********************************************
            integer(ikind) :: indexq(12), i

            ! material properties
            mu  =  props(1) ! props(1) -- Young's modulus
			et  =  props(2) !
            Gf  =  props(3) ! props(4) -- fracture energy
            lb  =  props(4) ! props(5) -- length scale            
			rho =  props(5) ! props(6) -- density 
			time_step  =  props(6)
            
            ! integration points
            !gp = (/ 0.d0 /)
            !gw = (/  2.d0 /)
			
			gp = (/ -1.d0, 1.d0 /) / dsqrt(3.d0)
            gw = (/  1.d0, 1.d0 /)
            
            ! dof interchange
            indexq = (/ 1,2,9, 3,4,10, 5,6,11, 7,8,12 /)
            ! interchange the locations of dofs
            QQ = 0.d0
            do i = 1, 12
              QQ(indexq(i),i) = 1.d0
            end do             
            
            bInitialized = .true.
            
            return
          end subroutine Initialize
      !========================================================================= 
      end module ModelParam

!**********************************************************************************************************
!
      module FEM
!
!**********************************************************************************************************
        use NumKind
        implicit none

        contains      
          !==================shape function and its derivative with xi and eta======================    
          subroutine shapefuc(n,dn_xieta,xi,eta)
          
            implicit none      
            real(rkind) :: n(4), dn_xieta(2,4), xi, eta
			
			n(1) = 0.25d0*(1.d0 - xi)*(1.d0 - eta)
            n(2) = 0.25d0*(1.d0 + xi)*(1.d0 - eta)
            n(3) = 0.25d0*(1.d0 + xi)*(1.d0 + eta)
            n(4) = 0.25d0*(1.d0 - xi)*(1.d0 + eta)
            
            dn_xieta(1, 1) = -0.25d0*(1.d0 - eta)
            dn_xieta(1, 2) =  0.25d0*(1.d0 - eta)
            dn_xieta(1, 3) =  0.25d0*(1.d0 + eta)
            dn_xieta(1, 4) = -0.25d0*(1.d0 + eta)
            
            dn_xieta(2, 1) = -0.25d0*(1.d0 - xi)
            dn_xieta(2, 2) = -0.25d0*(1.d0 + xi)
            dn_xieta(2, 3) =  0.25d0*(1.d0 + xi)
            dn_xieta(2, 4) =  0.25d0*(1.d0 - xi)
			
            return 
          end subroutine shapefuc

          !===============traditional b matrix==============================================      
          subroutine b_matrix(dn_xy,det_jacb,coords,xi,eta)
          
            implicit none
            real(rkind) :: dn_xy(2,4), jacb(2,2), inv_jacb(2,2), coords(2,4)
            real(rkind) :: det_jacb, xi, eta
            
            !local varibles
            real(rkind) :: n(4), dn_xieta(2,4)
            integer(ikind) :: i, j
             
            ! shape functions 
            call shapefuc(n,dn_xieta,xi,eta)
            
            ! jacob matrix
            jacb = matmul(dn_xieta, transpose(coords))     
            call matinv(jacb,inv_jacb,det_jacb)			           
            
            !initialize varibles
            do i = 1,4
              dn_xy(1,i) = inv_jacb(1,1)*dn_xieta(1,i)
     &                + inv_jacb(1,2)*dn_xieta(2,i) 
              dn_xy(2,i) = inv_jacb(2,1)*dn_xieta(1,i)
     &                + inv_jacb(2,2)*dn_xieta(2,i)  
            end do
     
            return
          end subroutine b_matrix
		  
		 !********************************************************************
		  subroutine bf_matrix(nn,bf,det_jacb,coords,xi,eta)
          
            implicit none
            real(rkind) :: n(4), dn_xieta(2,4), nn(2,8), bf(4,8), coords(2,4)
            real(rkind) :: xi, eta, det_jacb
			
			!local varibles
			real(rkind) :: dn_xy(2,4)
            integer(ikind) :: i
             
            ! shape functions 
            call shapefuc(n,dn_xieta,xi,eta)
			call b_matrix(dn_xy,det_jacb,coords,xi,eta)
			
			nn = 0.d0
			do i = 1,4
			  nn(1,2*i-1) = n(i)
			  nn(2,2*i) = n(i)
			end do
			
			bf = 0.d0
			
			do i = 1,4
              bf(1,2*i-1) = dn_xy(1,i)
			  bf(2,2*i) = dn_xy(1,i)
			  bf(3,2*i-1) = dn_xy(2,i)
			  bf(4,2*i) = dn_xy(2,i)
            end do
			
            return
          end subroutine bf_matrix 
		 
		 !********************************************************************
		  subroutine be_matrix(be,bg,F,coords,xi,eta)
          
            implicit none
            real(rkind) :: be(3,8), bg(4,8), F(2,2), coords(2,4)
            real(rkind) :: xi, eta, det_jacb
			
			!local varibles
			real(rkind) :: dn_xy(2,4)
            integer(ikind) :: i
             
            ! shape functions 
			call b_matrix(dn_xy,det_jacb,coords,xi,eta)
			
			be = 0.d0
			bg = 0.d0
			
			do i = 1,4
              be(1,2*i-1) = dn_xy(1,i)*F(1,1)
			  be(1,2*i) = dn_xy(1,i)*F(2,1)
			  
			  be(2,2*i-1) = dn_xy(2,i)*F(1,2)
              be(2,2*i) = dn_xy(2,i)*F(2,2)
			  
			  be(3,2*i-1) = dn_xy(2,i)*F(1,1)+dn_xy(1,i)*F(1,2)
			  be(3,2*i) = dn_xy(2,i)*F(2,1)+dn_xy(1,i)*F(2,2)
            end do
			
			do i = 1,4
              bg(1,2*i-1) = dn_xy(1,i)
			  bg(2,2*i-1) = dn_xy(2,i)
			  bg(3,2*i) = dn_xy(1,i)
			  bg(4,2*i) = dn_xy(2,i)
            end do
			
            return
          end subroutine be_matrix 
		  
		!********************************************************************
		  subroutine bd_matrix(nd,bd,det_jacb,coords,xi,eta)
          
            implicit none
            real(rkind) :: n(4), dn_xieta(2,4), nd(4), bd(2,4), coords(2,4)
            real(rkind) :: xi, eta, det_jacb
            
            !local varibles
			real(rkind) :: dn_xy(2,4)
            integer(ikind) :: i
             
            ! shape functions 
            call shapefuc(n,dn_xieta,xi,eta)
			call b_matrix(dn_xy,det_jacb,coords,xi,eta)
			
            nd = n   
			bd = 0.d0
            ! B matrix for damage
            do i = 1,4
              bd(1,i) = dn_xy(1,i)
              bd(2,i) = dn_xy(2,i)
            end do
          
            return
          end subroutine bd_matrix
      
        !********************************************************************
        ! define the dyadic function
          function dyadic(vector1,vector2, vlen)
        !********************************************************************
            integer (ikind) :: vlen, i, j
            real    (rkind) :: vector1(vlen),vector2(vlen)
            real    (rkind) :: dyadic(vlen,vlen)
          
            do i = 1, vlen
              do j = 1, vlen
                dyadic(i,j) = vector1(i) * vector2(j)
              end do
            end do

            return
          end function dyadic

        ! define the dyadic function
          subroutine matinv(mat,inv_mat,det_mat)
        !********************************************************************
            real    (rkind) :: det_mat
            real    (rkind) :: mat(2,2),inv_mat(2,2)
          
            det_mat = mat(1,1)*mat(2,2) - mat(1,2)*mat(2,1)
	 
	        inv_mat(1, 1) = mat(2, 2)
            inv_mat(1, 2) =-mat(1, 2)
            inv_mat(2, 1) =-mat(2, 1)
            inv_mat(2, 2) = mat(1, 1)
            inv_mat = 1.d0/det_mat*inv_mat

            return
          end subroutine matinv

      end module FEM

!**********************************************************************************************************
!
      subroutine computemass(amass,u,coords)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        use FEM
        implicit none

        real(rkind):: u(12), mass_u(8,8), mass_d(4,4), mm(12,12), amass(12,12), coords(2,4)     
        ! local varibles
        real(rkind):: nn(2,8), bf(4,8), nd(4), bd(2,4), dd(4)
        real(rkind):: det_jacb, dvol, omega, domega, ddomega, phi       
        integer(ikind):: i, j  
		
		do i = 1, 4
		  dd(i)     = u(3*i)
        end do
		
		mass_u  = 0.d0
		mass_d  = 0.d0
        do i = 1, ngp
          do j = 1, ngp
		    call bf_matrix(nn,bf,det_jacb,coords,gp(j),gp(i))
			call bd_matrix(nd,bd,det_jacb,coords,gp(j),gp(i))
			
			phi  = dot_product(nd,dd) ! crack phase-field
	        call energeticFunc(omega,domega,ddomega,phi)
           
			dvol=  gw(i)*gw(j)*det_jacb
			mass_u =  mass_u + dvol*rho*omega*matmul(transpose(nn), nn)	
            mass_d =  mass_d + dvol*et*dyadic(nd, nd, 4)		
          end do
        end do
		
		!lumped mass matrix
		mm = 0.d0
		do i=1,8
          do j=1,8
            mm(i,i) = mm(i,i) + mass_u(i,j)
          enddo
        enddo
		do i=1,4
          do j=1,4
            mm(i+8,i+8) = mm(i+8,i+8) + mass_d(i,j)
          enddo
        enddo
		
		!remap matrix
		amass = matmul(matmul(transpose(QQ),mm),QQ)
		
        return 
      end subroutine computemass
	  
!**********************************************************************************************************
!
      subroutine neo_hookean(u,v,ru,coords,svars,energy,elemNum)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        use FEM
        implicit none
		
		real(rkind):: u(12), v(12), ru(8), coords(2,4), svars(4), energy(8)
       
        ! local varibles
        real(rkind):: nn(2,8), bf(4,8), be(3,8), bg(4,8), nd(4), bd(2,4), kuu(8,8)
		real(rkind):: F(2,2), ff(4), uu(8), dd(4), vv(8), vd(4), C(2,2), inv_C(2,2), B(2,2), vec_S(3)
		real(rkind):: Eye(2,2), S(2,2), Dijkl(2,2,2,2), D(3,3), sigma_S(4,4)
		real(rkind):: Index1(3), Index2(3)
		real(rkind):: det_jacb, detJ, trC, det_C, phi, v_phi, omega, domega, ddomega, dvol
		real(rkind):: strainEnergy, kineEnergy
		integer(ikind):: i, j, k, l, m, n, elemNum
		
		! extrat nodal displacement dofs
        do i = 1, 4
          uu(2*i-1) = u(3*i-2)
          uu(2*i)   = u(3*i-1)
		  dd(i)     = u(3*i)
		  vv(2*i-1) = v(3*i-2)
          vv(2*i)   = v(3*i-1)
		  vd(i)     = v(3*i)
        end do
		Eye = 0.d0
		Eye(1,1) = 1.d0
		Eye(2,2) = 1.d0
		
		ru = 0.d0
		Kuu = 0.d0
		energy(1) = 0.d0
		energy(2) = 0.d0
		allS11(elemNum) = 0.d0
		allS22(elemNum) = 0.d0
		allS12(elemNum) = 0.d0
		allEn(elemNum) = 0.d0
		do m = 1, ngp
          do n = 1, ngp
			call bf_matrix(nn,bf,det_jacb,coords,gp(n),gp(m))
			ff = matmul(bf,uu)
			F(1,1) = 1.d0 + ff(1)
			F(2,1) = ff(2)
			F(1,2) = ff(3)
			F(2,2) = 1.d0 + ff(4)
			
			detJ = F(1,1)*F(2,2) - F(1,2)*F(2,1)
			
		! compute PK2 stress
            C = matmul(transpose(F),F)
			call matinv(C,inv_C,det_C)
           	trC = C(1,1) + C(2,2)		
			
			S = mu*(Eye-detJ**(-2.d0)*inv_C)
			
		! compute matrix D	
			B = matmul(F,transpose(F))
			
			do i=1, 2
			  do j=1, 2
			    do k=1, 2
				  do l=1, 2
					Dijkl(i,j,k,l) = mu*detJ**(-2.d0)*(inv_C(i,l)*inv_C(k,j)+inv_C(i,k)*inv_C(j,l))
     &                + 2.d0*mu*detJ**(-2.d0)*inv_C(i,j)*inv_C(k,l)
				  end do
				end do
			  end do
			end do
			Index1 = (/ 1, 2, 1 /)
			Index2 = (/ 1, 2, 2 /)
			do i=1, 3
			  do j=1, 3
			  	D(i,j) = Dijkl(Index1(i),Index2(i),Index1(j),Index2(j))
			  end do
		      vec_S(i) = S(Index1(i),Index2(i))
			end do
			
		! compute omega
            call bd_matrix(nd,bd,det_jacb,coords,gp(n),gp(m))
			phi  = dot_product(nd,dd) ! crack phase-field
	        call energeticFunc(omega,domega,ddomega,phi) ! energetic function
			v_phi  = dot_product(nd,vd) ! crack phase-field
			
		! compute matrix Ak and Am
            sigma_S = 0.d0
            sigma_S(1:2,1:2) = S	
			sigma_S(3:4,3:4) = S
			call be_matrix(be,bg,F,coords,gp(n),gp(m))
			
			dvol =  gw(m)*gw(n)*det_jacb
			kuu = kuu + dvol*(matmul(matmul(transpose(be),omega*D),be) + matmul(matmul(transpose(bg),omega*sigma_S),bg))
			ru = ru + dvol*(omega*matmul(transpose(be),vec_S) + rho*domega*v_phi*matmul(transpose(nn),matmul(nn,vv)))
	        if(phi>0.9d0) then
			  ru = 0.d0
	        end if
			
		! compute energy
		    kineEnergy = 0.5d0*rho*dot_product(matmul(nn,vv),matmul(nn,vv))
			strainEnergy = mu/2.d0*((trC)+detJ**(-2.d0)-3.d0)
		    svars((m-1)*2+n) = max(strainEnergy-kineEnergy,svars((m-1)*2+n),Gf/(2.d0*c0*lb))
			energy(1) = energy(1) + dvol*omega*kineEnergy	
		    energy(2) = energy(2) + dvol*omega*strainEnergy
		
        ! compute user defined variables		
			allS11(elemNum) = allS11(elemNum)+S(1,1)
			allS22(elemNum) = allS22(elemNum)+S(2,2)
			allS12(elemNum) = allS12(elemNum)+S(1,2)
			allEn(elemNum) = allEn(elemNum)+strainEnergy-kineEnergy
			  
	      end do
        end do	
		
		allS11(elemNum) = allS11(elemNum)/(ngp**2.d0)
	    allS22(elemNum) = allS22(elemNum)/(ngp**2.d0)
		allS12(elemNum) = allS12(elemNum)/(ngp**2.d0)
		allEn(elemNum) = allEn(elemNum)/(ngp**2.d0)
		
        return
      end subroutine neo_hookean
!**********************************************************************************************************
!
      subroutine pfczm(u,v,rd,coords,svars,energy,elemNum)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        use FEM
        implicit none

        real(rkind):: u(12), v(12), rd(4), coords(2,4), svars(4), energy(8)
       
        ! local varibles
		real(rkind):: mass_d(4,4), dd_mass(4,4)
        real(rkind):: nd(4), bd(2,4), dd(4), vv(8), vd(4), d_0(4), d_1(4), r1(4), r0(4)
        real(rkind):: det_jacb, phi, omega, domega, ddomega, energy_crk
        real(rkind):: aalpha, dalpha, ddalpha, phi_source, dphi_source, dvol
        integer(ikind):: i, j, k, elemNum
        
        ! extrat nodal damage dofs
        do i = 1, 4
          dd(i) = u(3*i)
		  vv(2*i-1) = v(3*i-2)
          vv(2*i)   = v(3*i-1)
		  vd(i)     = v(3*i)
        end do
        
        ! initialize varibles
		mass_d  = 0.d0
        rd  = 0.d0
		energy(5) = 0.d0
		allD(elemNum) = 0.d0
        do i = 1, ngp
          do j = 1, ngp    		  
			  call bd_matrix(nd,bd,det_jacb,coords,gp(j),gp(i))

            ! crack driving force
              k = (i-1)*2+j
              energy_crk = svars(k)
            
              phi  = dot_product(nd,dd) ! crack phase-field
              call geometricFunc(aalpha,dalpha,ddalpha,phi) ! geometric function
              call energeticFunc(omega,domega,ddomega,phi) ! energetic function
     
              phi_source  = domega *energy_crk + Gf/(c0*lb)*dalpha
              dphi_source = ddomega*energy_crk + Gf/(c0*lb)*ddalpha

            ! residual for damage
              dvol =  gw(i)*gw(j)*det_jacb
			  mass_d =  mass_d + dvol*et*dyadic(nd, nd, 4)
              rd  =  rd  + dvol*(phi_source*nd + 2.d0*lb*Gf/c0*matmul(transpose(bd),matmul(bd, dd)))

            ! element matrices
			  energy(5) = energy(5) + dvol*Gf/c0*(aalpha/lb+lb*dot_product(matmul(bd, dd), matmul(bd, dd)))
			  
			  allD(elemNum) = allD(elemNum) + phi
		  end do
        end do
		allD(elemNum) = allD(elemNum) / (ngp**2.d0)
		
		!constraint of phase field
		do i=1,4
          do j=1,4
              dd_mass(i,i) = dd_mass(i,i)+mass_d(i,j)
          enddo
		  d_0(i) = 0.d0-dd(i)
		  d_1(i) = 1.d0-dd(i)
        enddo
		r1 = matmul(dd_mass,d_1)/time_step
		r0 = matmul(dd_mass,d_0)/time_step
	    do i=1,4
          if (-rd(i) > r1(i)) then
              rd(i) = -r1(i)
          endif
		  if (-rd(i) < r0(i)) then
              rd(i) = -r0(i)
          endif
		end do
		
        return 
      end subroutine pfczm
      
!**********************************************************************************************************
!
      subroutine computerhs(rhs,coords,u,v,svars,energy,elemNum)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        use FEM
        implicit none
		
		real(rkind):: rhs(12), coords(2,4), svars(4), u(12), v(12), energy(8)
        integer(ikind):: elemNum
		real(rkind):: ru(8), rd(4), rr(12)
		
		call neo_hookean(u,v,ru,coords,svars,energy,elemNum)
		call pfczm(u,v,rd,coords,svars,energy,elemNum)
		
		rr = 0.d0
		rr(1:8) = ru
        rr(9:12) = rd
		
		rhs = matmul(transpose(QQ),rr)
		
		return 
      end subroutine computerhs

!**********************************************************************************************************
!
      subroutine energeticFunc(omega,domega,ddomega,phi)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        implicit none
      
        real(rkind) :: omega, domega, ddomega, phi
        
        omega   =  (1.d0-phi)**2.d0 + TOL    
        domega  =  -2.d0*(1.d0-phi)
        ddomega =  2.d0

        return
      end subroutine energeticFunc
      
!**********************************************************************************************************
!
      subroutine geometricFunc(aalpha,dalpha,ddalpha,phi)
!
!**********************************************************************************************************
        use NumKind
        implicit none
        
        real(rkind) :: aalpha, dalpha, phi, ddalpha
        
		aalpha  = phi
        dalpha  = 1.d0
        ddalpha = 0.d0
        
        return 
      end subroutine geometricFunc  
  
!**********************************************************************************************************
!
  
      subroutine VUEL(nblock,rhs,amass,dtimeStable,svars,nsvars,
     &                energy,nnode,ndofel,props,nprops,jprops,
     &                njprops,coords,mcrd,u,du,v,a,jtype,jElem,
     &                time,period,dtimeCur,dtimePrev,kstep,kinc,
     &                lflags,dMassScaleFactor,predef,npredef,
     &                ndload, adlmag)
!**********************************************************************************************************

        use NumKind
        use ModelParam
        use FEM
        implicit none

       ! operational code keys
        integer (ikind), parameter :: jMassCalc = 1, jIntForceAndDtStable = 2, jExternForce = 3
       ! flag indices
        integer (ikind), parameter :: iProcedure = 1, iNlgeom = 2, iOpCode = 3, nFlags = 3
       ! energy array indices
        integer (ikind), parameter :: iElPd = 1, iElCd = 2, iElIe = 3, iElTs = 4, iElDd = 5, iElBv = 6,
     &            iElDe = 7, iElHe = 8, iUnused = 9, iElTh = 10, iElDmd = 11, iElDc = 12, nElEnergy = 12
       ! predefined variables indices
        integer (ikind), parameter :: iPredValueNew = 1, iPredValueOld = 2, nPred = 2     
       ! time indices
        integer (ikind), parameter :: iStepTime  = 1, iTotalTime = 2, nTime      = 2

!**********************************************************************************************************
      ! interface of vuel, DO NOT change !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        ! variables passed in
        integer (ikind), intent (in    ) :: nblock, nsvars, nnode, ndofel,
     &    nprops, njprops, mcrd, jtype, kstep, kinc, npredef, ndload 	 
        real (rkind), intent (in    ) :: dtimeCur, period, dtimePrev	 
        integer (ikind), intent (in    ) :: jElem(nblock),  lflags(*),
     &    jprops(njprops)
        real    (rkind), intent (in    ) :: props(nprops), coords(nblock,nnode,mcrd),
     &    u(nblock,ndofel), du(nblock,ndofel), v(nblock,ndofel), a(nblock,ndofel),
     &    time(nTime), dMassScaleFactor(nblock), adlmag(nblock),
     &    predef(nblock, nnode, npredef, nPred)
  
        ! variables to be updated (the update of energy(8) is optional)
        real    (rkind), intent (in out) :: dtimeStable(nblock), rhs(nblock,ndofel), 
     &    amass(nblock,ndofel,ndofel), svars(nblock,nsvars), energy(nblock,nElEnergy)
      ! interface of uel, DO NOT change !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !********************************************************************************************************               
      ! user coding to define rhs, amatrx, svars, energy and pnewdt (optional for the last two)
        ! initialize parameters, etc. 
		! meaning of svars: 1-4 H of integration points; 5-16 previous strain of integration points; 
		! 17-32 previous effective stress of integration points; 33-36 previous effective hydrostatic stress of integration points;
		! 37-40 previous internal energy of integration points; 41-44 previous effective driven energy of integration points;
		integer (ikind) :: kblock
        if (.not. bInitialized) call Initialize(props, nprops, jtype)
		if (lflags(iOpCode).eq.jMassCalc ) then
          do kblock = 1, nblock
            call computemass(amass(kblock,:,:),u(kblock,:),transpose(coords(kblock,:,:)))
          end do	  
        else if (lflags(iOpCode) .eq. jIntForceAndDtStable) then
          do kblock = 1, nblock
            call computerhs(rhs(kblock,:),transpose(coords(kblock,:,:)),u(kblock,:),v(kblock,:),svars(kblock,:),
     &                      energy(kblock,:),jElem(kblock))
            dtimeStable(kblock) = time_step
          end do	
        end if
		
		!write (*, *) 'amass = ', amass
		
        return
      end subroutine vuel
	  
!**********************************************************************************************************
      subroutine vusdfld(nblock,nstatev,nfieldv,nprops,ndir,nshr, 
     &                   jElemUid,kIntPt,kLayer,kSecPt,stepTime,
     &                   totalTime,dt,cmname,coordMp,direct,T, 
     &                   charLength,props,stateOld,stateNew,field)

        use NumKind
        use ModelParam
        use FEM
        implicit none
	    ! variables passed in
	    integer (ikind), intent (in    ) :: nblock, nstatev, nfieldv, nprops, 
     &	          ndir, nshr, kIntPt, kLayer, kSecPt
        real (rkind), intent (in    ) :: stepTime, totalTime, dt
		real (rkind), intent (in    ) :: coordMp(nblock,*), direct(nblock,3,3),
     &            T(nblock,3,3), charLength(nblock), props(nprops), stateOld(nblock,nstatev)
	    integer (ikind), intent (in    ) :: jElemUid(nblock)
        character(len=8) :: cmname
        ! variables to be updated
		real (rkind), intent (in out) :: stateNew(nblock,nstatev), field(nblock, nfieldv)
        integer (ikind) :: k
        
		do k = 1, nblock  
		  stateNew(k,1) = allS11(jElemUid(k)-NumEle)
		  stateNew(k,2) = allS22(jElemUid(k)-NumEle)
		  stateNew(k,3) = allS12(jElemUid(k)-NumEle)
		  stateNew(k,4) = allEn(jElemUid(k)-NumEle)
		  if (allD(jElemUid(k)-NumEle)>0.8d0) then
			stateNew(k,5) = 0.d0
		  end if
        end do

        return
      end subroutine vusdfld