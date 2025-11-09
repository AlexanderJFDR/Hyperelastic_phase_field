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
        real    (rkind), parameter :: TOL = 1.0d-12 
        ! number of guass points
        integer (ikind), parameter :: ngp = 2
        
        ! geometric function parameter
        real(rkind), parameter :: c0 = 8.d0/3.d0
		
		! user defined variables
		integer (ikind), parameter :: NodeNum = 111595, NumEle=37126
        real(rkind), save :: allS11(NumEle*4), allS22(NumEle*4), allS12(NumEle*4), allEn(NumEle*4), allD(NumEle)
        
        ! 
        real(rkind) :: mu, et, Gf, ft, lb, rho      
        real(rkind) :: gp(ngp), gw(ngp)
        real(rkind) :: QQ(24,24) 

        !
        contains

        !===================================
          subroutine Initialize(props, nprops, istype)
        !===================================

            integer (ikind), intent (in) :: nprops, istype
            real    (rkind), intent (in) :: props(nprops)

            !********************************************
            integer(ikind) :: indexq(24), i

            ! material properties
            mu  =  props(1) ! props(1) -- Young's modulus
			et  =  props(2) !
            ft  =  props(3) ! props(3) -- failure strength
            Gf  =  props(4) ! props(4) -- fracture energy
            lb  =  props(5) ! props(5) -- length scale            
			rho =  props(6) ! props(6) -- density 
            
            ! integration points
            !gp = (/ 0.d0 /)
            !gw = (/  2.d0 /)
			
			gp = (/ -1.d0, 1.d0 /) / dsqrt(3.d0)
            gw = (/  1.d0, 1.d0 /)
            
            ! dof interchange
            indexq = (/ 1,2,17, 3,4,18, 5,6,19, 7,8,20, 9,10,21, 11,12,22, 13,14,23, 15,16,24 /)
            ! interchange the locations of dofs
            QQ = 0.d0
            do i = 1, 24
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
            real(rkind) :: n(8), dn_xieta(2,8), xi, eta
			
			n(1) = 0.25d0*(1.d0-xi)*(1.d0-eta)-0.25d0*(1.d0-xi**2)*(1.d0-eta)
     &           -0.25d0*(1.d0-xi)*(1.d0-eta**2)
            n(2) = 0.25d0*(1.d0+xi)*(1.d0-eta)-0.25d0*(1.d0-xi**2)*(1.d0-eta)
     &           -0.25d0*(1.d0+xi)*(1.d0-eta**2)
            n(3) = 0.25d0*(1.d0+xi)*(1.d0+eta)-0.25d0*(1.d0+xi)*(1.d0-eta**2)
     &           -0.25d0*(1.d0-xi**2)*(1.d0+eta)
            n(4) = 0.25d0*(1.d0-xi)*(1.d0+eta)-0.25d0*(1.d0-xi**2)*(1.d0+eta)
     &           -0.25d0*(1.d0-xi)*(1.d0-eta**2)
            n(5) = 0.5d0*(1.d0-xi**2)*(1.d0-eta)
            n(6) = 0.5d0*(1.d0+xi)*(1.d0-eta**2)
            n(7) = 0.5d0*(1.d0-xi**2)*(1.d0+eta)
            n(8) = 0.5d0*(1.d0-xi)*(1.d0-eta**2)
            
            dn_xieta(1, 1) =  0.25d0*(1.d0-eta)*(2.d0*xi+eta)
            dn_xieta(1, 2) =  0.25d0*(1.d0-eta)*(2.d0*xi-eta)
            dn_xieta(1, 3) =  0.25d0*(1.d0+eta)*(2.d0*xi+eta)
            dn_xieta(1, 4) =  0.25d0*(1.d0+eta)*(2.d0*xi-eta)
            dn_xieta(1, 5) = -xi*(1.d0-eta)
            dn_xieta(1, 6) =  0.5d0*(1.d0-eta**2)
            dn_xieta(1, 7) = -xi*(1.d0+eta)
            dn_xieta(1, 8) = -0.5d0*(1.d0-eta**2)
            
            dn_xieta(2, 1) =  0.25d0*(1.d0-xi)*(xi+2.d0*eta)
            dn_xieta(2, 2) = -0.25d0*(1.d0+xi)*(xi-2.d0*eta)
            dn_xieta(2, 3) =  0.25d0*(1.d0+xi)*(xi+2.d0*eta)
            dn_xieta(2, 4) = -0.25d0*(1.d0-xi)*(xi-2.d0*eta)
            dn_xieta(2, 5) = -0.5d0*(1.d0-xi**2)
            dn_xieta(2, 6) = -eta*(1.d0+xi)
            dn_xieta(2, 7) =  0.5d0*(1.d0-xi**2)
            dn_xieta(2, 8) = -eta*(1.d0-xi)
			
            return 
          end subroutine shapefuc

          !===============traditional b matrix==============================================      
          subroutine b_matrix(dn_xy,det_jacb,coords,xi,eta)
          
            implicit none
            real(rkind) :: dn_xy(2,8), jacb(2,2), inv_jacb(2,2), coords(2,8)
            real(rkind) :: det_jacb, xi, eta
            
            !local varibles
            real(rkind) :: n(8), dn_xieta(2,8)
            integer(ikind) :: i, j
             
            ! shape functions 
            call shapefuc(n,dn_xieta,xi,eta)
            
            ! jacob matrix
            jacb = matmul(dn_xieta, transpose(coords))     
            call matinv(jacb,inv_jacb,det_jacb)			           
            
            !initialize varibles
            do i = 1,8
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
            real(rkind) :: n(8), dn_xieta(2,8), nn(2,16), bf(4,16), coords(2,8)
            real(rkind) :: xi, eta, det_jacb
			
			!local varibles
			real(rkind) :: dn_xy(2,8)
            integer(ikind) :: i
             
            ! shape functions 
            call shapefuc(n,dn_xieta,xi,eta)
			call b_matrix(dn_xy,det_jacb,coords,xi,eta)
			
			nn = 0.d0
			do i = 1,8
			  nn(1,2*i-1) = n(i)
			  nn(2,2*i) = n(i)
			end do
			
			bf = 0.d0
			
			do i = 1,8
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
            real(rkind) :: be(3,16), bg(4,16), F(2,2), coords(2,8)
            real(rkind) :: xi, eta, det_jacb
			
			!local varibles
			real(rkind) :: dn_xy(2,8)
            integer(ikind) :: i
             
            ! shape functions 
			call b_matrix(dn_xy,det_jacb,coords,xi,eta)
			
			be = 0.d0
			bg = 0.d0
			
			do i = 1,8
              be(1,2*i-1) = dn_xy(1,i)*F(1,1)
			  be(1,2*i) = dn_xy(1,i)*F(2,1)
			  
			  be(2,2*i-1) = dn_xy(2,i)*F(1,2)
              be(2,2*i) = dn_xy(2,i)*F(2,2)
			  
			  be(3,2*i-1) = dn_xy(2,i)*F(1,1)+dn_xy(1,i)*F(1,2)
			  be(3,2*i) = dn_xy(2,i)*F(2,1)+dn_xy(1,i)*F(2,2)
            end do
			
			do i = 1,8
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
            real(rkind) :: n(8), dn_xieta(2,8), nd(8), bd(2,8), coords(2,8)
            real(rkind) :: xi, eta, det_jacb
            
            !local varibles
			real(rkind) :: dn_xy(2,8)
            integer(ikind) :: i
             
            ! shape functions 
            call shapefuc(n,dn_xieta,xi,eta)
			call b_matrix(dn_xy,det_jacb,coords,xi,eta)
			
            nd = n   
			bd = 0.d0
            ! B matrix for damage
            do i = 1,8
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
      subroutine neo_hookean(u,Am,Ak,rru,coords,svars,energy,elemNum)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        use FEM
        implicit none
		
		real(rkind):: u(24), Am(16,16), Ak(16,16), rru(16), coords(2,8), svars(20), energy(8)
       
        ! local varibles
        real(rkind):: nn(2,16), bf(4,16), be(3,16), bg(4,16), nd(8), bd(2,8)
		real(rkind):: F(2,2), ff(4), uu(16), dd(8), C(2,2), inv_C(2,2), B(2,2), vec_S(3)
		real(rkind):: Eye(2,2), S(2,2), Dijkl(2,2,2,2), D(3,3), sigma_S(4,4)
		real(rkind):: Index1(3), Index2(3)
		real(rkind):: det_jacb, detJ, trC, det_C, phi, omega, domega, ddomega, dvol
		integer(ikind):: i, j, k, l, m, n, elemNum
		
		! extrat nodal displacement dofs
        do i = 1, 8
          uu(2*i-1) = u(3*i-2)
          uu(2*i)   = u(3*i-1)
		  dd(i)     = u(3*i)
        end do
		Eye = 0.d0
		Eye(1,1) = 1.d0
		Eye(2,2) = 1.d0
		
		Am  = 0.d0
		Ak  = 0.d0
		rru = 0.d0
		energy(2) = 0.d0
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
     &                  + 2.d0*mu*detJ**(-2.d0)*inv_C(i,j)*inv_C(k,l)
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
			
		! compute matrix Ak and Am
              sigma_S = 0.d0
              sigma_S(1:2,1:2) = S	
			  sigma_S(3:4,3:4) = S
			  call be_matrix(be,bg,F,coords,gp(n),gp(m))
			
			  dvol =  gw(m)*gw(n)*det_jacb
			  Ak = Ak + dvol*(matmul(matmul(transpose(be),omega*D),be) + matmul(matmul(transpose(bg),omega*sigma_S),bg))
			  Am =  Am + dvol*rho*matmul(transpose(nn), nn)
			  
			  rru = rru - omega*dvol*matmul(transpose(be),vec_S)
			
		! compute energy	
		      energy(2) = mu/2.d0*((trC)+detJ**(-2.d0)-3.d0)
		      svars((m-1)*2+n) = max(energy(2),svars((m-1)*2+n),Gf/(2.d0*c0*lb))
		
        ! compute user defined variables		
			  allS11(4*(elemNum-1)+(m-1)*2+n) = S(1,1)
			  allS22(4*(elemNum-1)+(m-1)*2+n) = S(2,2)
			  allS12(4*(elemNum-1)+(m-1)*2+n) = S(1,2)
			  allEn(4*(elemNum-1)+(m-1)*2+n) = mu/2.d0*((trC)+detJ**(-2.d0)-3.d0)
			  
	      end do
        end do	
	  
        return
      end subroutine neo_hookean
!**********************************************************************************************************
!
      subroutine pfczm(u,rd,kdd,coords,svars,energy,elemNum,dt)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        use FEM
        implicit none

        real(rkind):: u(24), rd(8), kdd(8,8), coords(2,8), svars(20), energy(8)
       
        ! local varibles
        real(rkind):: nd(8), bd(2,8), dd(8)
        real(rkind):: det_jacb, phi, omega, domega, ddomega, energy_crk
        real(rkind):: aalpha, dalpha, ddalpha, phi_source, dphi_source, dvol, dt
        integer(ikind):: i, j, k, elemNum
        
        ! extrat nodal damage dofs
        do i = 1, 8
          dd(i) = u(3*i)
        end do
        
        ! initialize varibles
        rd  = 0.d0
        kdd = 0.d0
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
              rd  =  rd  - dvol*(phi_source*nd + 2.d0*lb*Gf/c0
     &            * matmul(transpose(bd),matmul(bd, dd)) + et/dt*nd*(phi-svars(k+4)))

            ! element matrices
              kdd =  kdd + dvol*((dphi_source)*dyadic(nd, nd, 8)
     &            +  2.d0*lb*Gf/c0*matmul(transpose(bd),bd) + et/dt*dyadic(nd, nd, 8))
            	
			  energy(5) = energy(5) + dvol*Gf/c0*(aalpha/lb+lb*dot_product(matmul(bd, dd), matmul(bd, dd)))
			  
			  allD(elemNum) = allD(elemNum) + phi
			  svars(k+4) = phi
		  end do
        end do
		allD(elemNum) = allD(elemNum) / 4.d0
		
        return 
      end subroutine pfczm
      
!**********************************************************************************************************
!
      subroutine energeticFunc(omega,domega,ddomega,phi)
!
!**********************************************************************************************************
        use NumKind
        use ModelParam
        implicit none
      
        real(rkind) :: omega, domega, ddomega, phi
        
        omega   =  (1.d0-phi)**2.d0       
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
      subroutine UEL(rhs, amatrx, svars, energy, ndofel, nrhs, nsvars,
     &               props, nprops, coords, mcrd, nnode, 
     &               u, du, v, a, jtype, time, dtime, kstep, 
     &               kinc, jelem, params, ndload, jdltyp, adlmag,
     &               predef, npredf, lflags, mlvarx, ddlmag, mdload,
     &               pnewdt, jprops,njprop,period)
!**********************************************************************************************************

        use NumKind
        use ModelParam
        implicit none

!**********************************************************************************************************
      ! interface of uel, DO NOT change !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        ! variables passed in
        integer (ikind), intent (in    ) :: ndofel, mlvarx, nrhs, 
     &    nsvars, nprops, mcrd, nnode, jtype, kstep, kinc, jelem, 
     &    ndload,npredf, mdload, njprop
     
        integer (ikind), intent (in    ) :: jdltyp(mdload,*), 
     &    lflags(*), jprops(njprop)
     
        real    (rkind), intent (in    ) :: props(nprops), 
     &    coords(mcrd,nnode), u(ndofel), du(mlvarx,*), v(ndofel), 
     &    a(ndofel), time(2), params(3), adlmag(mdload,*),
     &    ddlmag(mdload,*), predef(2,npredf,nnode), dtime, period
     
        ! variables can be updated
        real    (rkind), intent (in out) :: pnewdt
  
        ! variables to be updated (the update of energy(8) is optional)
        real    (rkind), intent (in out) :: rhs(mlvarx,nrhs), 
     &    amatrx(ndofel,ndofel), svars(nsvars), energy(8)
      ! interface of uel, DO NOT change !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !********************************************************************************************************
      !                   
      ! user coding to define rhs, amatrx, svars, energy and pnewdt (optional for the last two)
      !
        real(rkind):: Am(16,16), Ak(16,16), Ac(16,16), rd(8), ru(16), rru(16), kdd(8,8), kuu(16,16)
		real(rkind):: rr(24), kk(24,24), uu(16), vv(16), aa(16)
        real(rkind):: alpha, beta, gamma, dadu, dvdu
		integer(ikind):: i

        ! initialize parameters, etc.                     
        if (.not. bInitialized) call Initialize(props, nprops, jtype)
        
		do i = 1, 8
          uu(2*i-1) = u(3*i-2)
          uu(2*i)   = u(3*i-1)
		  vv(2*i-1) = v(3*i-2)
          vv(2*i)   = v(3*i-1)
		  aa(2*i-1) = a(3*i-2)
          aa(2*i)   = a(3*i-1)
        end do
		
		call neo_hookean(u,Am,Ak,rru,coords,svars,energy,jelem)
		call pfczm(u,rd,kdd,coords,svars,energy,jelem,dtime)
		
        ! right now only Q4 element is implemented
        if (lflags(1).EQ.1 .OR. lflags(1).EQ.2) then 	
		  kuu = Ak
          ru = rru ! applies to hybrid formulation
		  
		else if (lflags(1).EQ.11 .OR. lflags(1).EQ.12) then
		  alpha = params(1)
          beta  = params(2)
          gamma = params(3)
     
          dadu = 1.d0/(beta*dtime**2.d0)
		  dvdu = gamma/(beta*dtime)
		  
		! Ac = 0.0006d0*Am + 0.00026d0*Ak  
		  Ac = 0.d0
          kuu = dadu*Am + dvdu*(1.d0+alpha)*Ac +(1.d0+alpha)*Ak
		  ru = -matmul(Am,aa) -(1.d0+alpha)*matmul(Ac,vv) - (1.d0+alpha)*matmul(Ak,uu) + alpha*svars(9:24)	
	      svars(9:24) = matmul(Ac,vv)+matmul(Ak,uu)
        end if
		
		rr = 0.d0
		rr(1:16) = ru
        rr(17:24) = rd
        
        kk = 0.d0
        kk(1:16, 1:16) = kuu
        kk(17:24, 17:24) = kdd
		
        rhs(:,1)     = matmul(transpose(QQ),rr)
        amatrx = matmul(matmul(transpose(QQ),kk),QQ)
		
        return

      end subroutine uel
	  
!**********************************************************************************************************
      subroutine usdfld(field,statev,pnewdt,direct,t,celent,
     &                   time,dtime,cmname,orname,nfield,nstatev,noel,npt,layer,
     &                   kspt,kstep,kinc,ndi,nshr,coord,jmac,jmatyp,matlayo,laccfla)

        use NumKind
        use ModelParam
        use FEM
        implicit none
	    ! variables passed in
	    integer (ikind), intent (in    ) :: nfield, nstatev, noel, npt, layer,
     &	          kspt, kstep, kinc, ndi, nshr
        real (rkind), intent (in    ) :: pnewdt, celent, dtime
		real (rkind), intent (in    ) :: direct(3,3), t(3,3), time(2), coord(2), 
     &            jmac(*), jmatyp(*), matlayo(*), laccfla(*)
        character(len=8) :: cmname, orname
        ! variables to be updated
		real (rkind), intent (in out) :: statev(nstatev), field(nfield)
		
		statev(1) = allS11(4*(noel-NumEle-1)+npt)
		statev(2) = allS22(4*(noel-NumEle-1)+npt)
		statev(3) = allS12(4*(noel-NumEle-1)+npt)
		statev(4) = allEn(4*(noel-NumEle-1)+npt)
		if (allD(noel-NumEle)>0.9d0) then
	      statev(5) = 0.d0
		end if
		  
        return
      end subroutine usdfld	  