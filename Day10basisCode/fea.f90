module fea

    !! This module contains procedures that are common to FEM-analysis

    implicit none
    save
    private
    public :: displ, initial, buildload, buildstiff, enforce, recover, compliance, eigen, mmul, Newton_Raphson, Residual, enforce_NR, recover_NR

contains

!
!--------------------------------------------------------------------------------------------------
!

    subroutine Newton_Raphson

        use fedata
        use numeth
        use processor
        use plane42rectskewd

        integer, parameter :: n_incr = 400, i_max = 500
        integer, dimension(mdim) :: edof
        real(wp) :: delta_p(2*nn), delta_D(2*nn), D_i(2*nn)
        real(wp), parameter :: tol = 1.0e-5_wp
        integer :: e, i, y, n, idof, j, load_dof, dir, idx
        real(wp), dimension(:), allocatable :: plotval
        ! Logical argument for convergence test
        logical :: converged

        print *, 'mat 1: E=', mprop(1)%young, ' thk=', mprop(1)%thk, ' area=', mprop(1)%area
        print *, 'mat 2: E=', mprop(2)%young, ' thk=', mprop(2)%thk, ' area=', mprop(2)%area

        ! Make file to save data to plot
        ! open (42, file='deformations.dat', status='replace')
        open (67, file = 'Buckling.dat', status='replace')

        neqn = 2*nn

        call buildload

        ! Reset all values
        d = 0.0_wp
        p_0 = 0.0_wp
        delta_p = p/n_incr

        do n = 1, n_incr
            ! Add an incremental load to p_0, for n = 1, p_1 = 0 + p/n_incr
            p_0 = p_0 + delta_p
            ! Call the displacement up till this point, for n = 1, d = 0
            D_i = d

            ! Set converged to false befor iteration
            converged = .false.
            do i = 0, i_max

                ! Calling residual vector
                call residual(D_i)

                ! Go through number of boundary conditions
                do y = 1, nb
                    ! Find global dof which is locked
                    idof = int(2*(bound(y,1)-1) + bound(y,2))
                    ! Set locked DOFs to zero
                    R_vec(idof) = 0
                end do

                ! Check if convergence is met
                if (norm2(R_vec)<= tol * norm2(p)) then
                    ! Note convergence by setting boolean to true
                    converged = .true.
                    exit
                end if

                ! Assembling stiffness matrix
                call buildstiff(D_i)

                ! Enforce boundary conditions on Kmat
                call enforce_NR
            
                ! Use factor, solve/bfactor, bsolve from DISPL
                if (.not. banded) then
                    ! Factor stiffness matrix
                    call factor(kmat)
                    ! Solve for displacement vector
                    R_vec = -R_vec
                    call solve(kmat, R_vec)
                else
                    ! Factor banded stiffness matrix
                    call bfactor(kmat)
                    ! Solve for displacement vector
                    R_vec = -R_vec
                    call bsolve(kmat, R_vec)
                end if

                ! bsolve/solve returns values with last input-vector => update delta_D
                delta_D(1:neqn) = R_vec(1:neqn)
            
                ! Add displacement-change to n-th Displacement for 
                D_i(1:neqn) = D_i(1:neqn) + delta_D(1:neqn)

            end do


            ! Checking if convergence was met
            if (.not. converged) then
                ! Print warning if convergence was not achieved
                print *, 'Did not converge in load step n =', n, ' after i_max =', i_max, ' iterations'
            end if

            ! Save iteration in d
            d(1:neqn) = D_i(1:neqn)
            
            !Note the displacement for plotting, script for von mises truss
            ! do j = 1, np
            !     ! Find dof of load in x and y-dir
            !     load_dof = int(2*(loads(j,2)-1) + loads(j,3))
            !     dir = int(loads(j,3))
            !     ! Add load, deformation and convergence-statement at load to external file
            !     write (42, '(3(1x, es20.10), 1x, i8)') p_0(load_dof), d(load_dof+1-dir), d(load_dof+2-dir), merge(1, 0, converged)
            ! end do

            ! Script to make data for plots, forces applied and displacements
            ! write (67, '(4(1x, es20.10))') p_0(2*(124-1)+2), p_0(2*(487-1)+2), d(2*(310-1)+1), d(2*(667-1)+1)
            ! write (67, '(4(1x, es20.10))') p_0(2*(2396-1)+2), p_0(2*(487-1)+2), d(2*(1328-1)+1), d(2*(667-1)+1)
            ! write (67, '(4(1x, es20.10))') p_0(2*(8394-1)+2), p_0(2*(487-1)+2), d(2*(4659-1)+1), d(2*(667-1)+1)
            ! write (67, '(4(1x, es20.10))') p_0(2*(21592-1)+2), p_0(2*(21610-1)+2), d(2*(11966-1)+1), d(2*(10823-1)+1)
            ! write (67, '(4(1x, es20.10))') p_0(2*(21595-1)+2), p_0(2*(21610-1)+2), d(2*(10796-1)+1), d(2*(10823-1)+1)
            
            ! T240
            ! write (67, '(4(1x, es20.10))') p_0(2*(2397-1)+2), p_0(2*(2406-1)+2), d(2*(1328-1)+1), d(2*(1213-1)+1)
            ! write (67, '(4(1x, es20.10))') p_0(2*(4315-1)+2), p_0(2*(2406-1)+2), d(2*(2390-1)+1), d(2*(1213-1)+1)
            write (67, '(4(1x, es20.10))') p_0(2*(8151-1)+2), p_0(2*(8185-1)+2), d(2*(4514-1)+1), d(2*(4565-1)+1)

        end do

        ! Recover stress
        call recover_NR

        ! Output results
        call output

        ! Plot deformed structure
        call plotmatlabdef('Deformed')

        ! Plot element values
        allocate (plotval(ne))
        do e = 1, ne
            ! Allocated different stresses to elements
            if (element(e)%id == 1) then

                plotval(e) = stress(e,1)
            ! Allocated different stresses to elements    
            else if (element(e)%id == 2) then
                plotval(e) = stress(e,2)
            end if
        end do
        call plotmatlabeval('Normal stress',plotval)
        call plotmatlabeval('von Mises', stress_eq(:, 1))
        call plotmatlabevec('Principal stresses', stress_eq(:, 2), stress_eq(:, 3), stress_eq(:, 4))

    end subroutine Newton_Raphson

!
!--------------------------------------------------------------------------------------------------
!

    subroutine residual(D_i)

        use fedata
        use plane42rectskewd
        use link1

        real(wp), intent(in) :: D_i(:)
        real(wp) :: de(8)
        integer :: e, i, j, y
        real(wp), dimension(mdim) :: xe

        integer :: nen, edof(8)
        real(wp) :: young, nu, thk, dens, R_int(8), area

        neqn = 2*nn

        R_vec = 0.0_wp

        do e = 1, ne
            nen = element(e)%numnode
            ! Picking out the different edofs
            do y = 1, nen
                edof(2*y-1) = 2 * element(e)%ix(y) - 1
                edof(2*y)   = 2 * element(e)%ix(y)
                xe(2*y-1) = x(element(e)%ix(y),1)
                xe(2*y) = x(element(e)%ix(y),2)
            end do                    
            
            de(1:2*nen) = D_i(edof(1:2*nen))

            ! Making residual based on element type
            select case( element(e)%id )
                case( 1 )
                    young = mprop(element(e)%mat)%young
                    area  = mprop(element(e)%mat)%area
                    call link1_residual(xe(1:4), young, area, de(1:4), R_int(1:4))
                case( 2 )
                    young = mprop(element(e)%mat)%young
                    nu = mprop(element(e)%mat)%nu
                    thk = mprop(element(e)%mat)%thk
                    dens = mprop(element(e)%mat)%dens
                    call plane42rect_residual(xe, young, nu, thk, dens, R_int, de)
            end select
            
            ! Translating the element wise intertal residual to global
            R_vec(edof(1:2*nen)) = R_vec(edof(1:2*nen)) + R_int(1:2*nen)
                
        end do

        ! Calculating the global residual
        R_vec = R_vec - p_0

    end subroutine residual

!
!--------------------------------------------------------------------------------------------------
!
    subroutine initial

        !! This subroutine is mainly used to allocate vectors and matrices

        use fedata
        use link1
        use plane42rectskewd

! Hint for continuum elements:
        !integer, parameter :: mdim = 8
        integer, dimension(mdim) :: edof
        integer :: e, i, nen

        ! This subroutine computes the number of global equation,
        ! half bandwidth, etc and allocates global arrays.

        ! Calculate number of equations
        neqn = 2*nn

        if (.not. banded) then
            allocate (kmat(neqn, neqn))
        else
            ! Making sure bw = 0
            bw = 0
            ! Looping through the different elements
            do e = 1, ne
                ! Number of nodes in element
                nen = element(e)%numnode
                ! Picking out the different edofs
                do i = 1, nen
                    edof(2*i-1) = 2 * element(e)%ix(i) - 1
                    edof(2*i)   = 2 * element(e)%ix(i)
                end do
                ! Updating bw if the bandwith of the element is bigger than the previous ones
                bw = max(bw, (maxval(edof(1:2*nen)) - minval(edof(1:2*nen)) + 1))
            end do
            allocate (kmat(bw, neqn))
        end if
        allocate (R_vec(neqn))
        allocate (p(neqn), d(neqn), p_0(neqn))
        allocate (strain(ne, 3), stress(ne, 3))
        allocate (stress_eq(ne, 4))

        ! Initial stress and strain
        strain = 0
        stress = 0
        stress_eq = 0
    end subroutine initial
!
!--------------------------------------------------------------------------------------------------
!
    subroutine displ

        !! This subroutine calculates displacements

        use fedata
        use numeth
        use processor

        integer :: e
        real(wp), dimension(:), allocatable :: plotval
        real(wp) :: d0(2*nn)
        d0 = 0.0_wp

        ! Build load-vector
        call buildload

        ! Build stiffness matrix
    
        call buildstiff(d0)

        ! Remove rigid body modes
        call enforce

        if (.not. banded) then
            ! Factor stiffness matrix
            call factor(kmat)
            ! Solve for displacement vector
            call solve(kmat, p)
        else
            ! Factor banded stiffness matrix
            call bfactor(kmat)
            ! Solve for displacement vector
            call bsolve(kmat, p)
        end if

        ! Transfer results
        d(1:neqn) = p(1:neqn)

        ! Recover stress
        call recover

        ! Output results
        call output

        ! Plot deformed structure
        call plotmatlabdef('Deformed')

        ! Plot element values
        allocate (plotval(ne))
        do e = 1, ne
            ! Allocated different stresses to elements
            if (element(e)%id == 1) then
                plotval(e) = stress(e,1)
            ! Allocated different stresses to elements    
            else if (element(e)%id == 2) then
                plotval(e) = stress(e,3)
            end if
        end do
        call plotmatlabeval('Shear stress',plotval)
        call plotmatlabeval('von Mises', stress_eq(:, 1))
        call plotmatlabevec('Principal stresses', stress_eq(:, 2), stress_eq(:, 3), stress_eq(:, 4))

    end subroutine displ
!
!--------------------------------------------------------------------------------------------------
!
    subroutine eigen

        !! This subroutine calculates displacements

        use fedata
        use numeth
        use processor

        integer :: e, i, j, neig, n_c, idof, niter_max, niter
        real(wp) :: c, tol, rp
        real(wp), dimension(:), allocatable :: plotval
        real(wp), dimension(:), allocatable :: xv, yv, lambda, xv_old, yv_old
        real(wp), dimension(:,:), allocatable :: zmat
        logical, allocatable :: is_fixed(:)
        ! For the plotting
        real(wp) :: len_model, scale_mode, tvec(2)
        real(wp) :: d0(2*nn)

        ! Give vector right dimensions
        allocate(xv(neqn), yv(neqn), is_fixed(neqn), xv_old(neqn), yv_old(neqn))
        
        ! Scheme to count amount of unique boundary conditions
        is_fixed = .false.
        ! Limit of p-iterations
        niter_max = 300
        ! Tolerance criterion
        tol = 1.0e-10_wp
        ! Iterates through number of boundary condtitions
        do i = 1, nb
            ! Translates the boundary condition to global DOF
            idof = int(2*(bound(i,1)-1) + bound(i,2))
            ! Sets DOF true to count up amount of unique BC's
            is_fixed(idof) = .true.
        end do
        ! Counts up amount of unique BC's
        n_c = count(is_fixed)
        ! Calculates number of eigenfrequencies
        neig = neqn - n_c
        ! With many modes, the later modes are computationally heavy and innaccurate
        neig = min(neig, 10)
        
        ! After neig calculation, give the rest the right values
        allocate(dmat(neqn, neig), zmat(neqn, neig), lambda(neig), omega(neig))
        ! Allocating me_all: the element mass matrices
        allocate(me_all(mdim, mdim, ne))
        ! Resetting value
        me_all = 0.0_wp

        ! Build load-vector
        call buildload

        ! Build stiffness matrix
        call buildstiff(d0)

        ! Remove rigid body modes
        call enforce

        if (.not. banded) then
            ! Factor stiffness matrix
            call factor(kmat)
        else
            ! Factor banded stiffness matrix
            call bfactor(kmat)
        end if

        do i = 1, neig
            xv = 1.0_wp
            call mmul(xv, yv)
            do j = 1, i-1
                call mmul(dmat(:,j), zmat(:,j))
            end do
            ! Iterate
            do niter = 1, niter_max
                where (is_fixed) yv = 0.0_wp
                xv_old = xv
                xv = yv
                call bsolve(kmat, xv)
                do j = 1, i-1
                    ! Calculate c
                    c = dot_product(xv, zmat(:,j))
                    ! Orthogonalize c
                    xv = xv - c * dmat(:, j)
                end do
                ! Save Y_{p-1}-value for later
                yv_old = yv
                ! Calculate new Y-value
                call mmul(xv, yv)
                ! Calculate rp
                rp = sqrt(dot_product(xv, yv))
                ! Calculate Y
                yv = yv/rp
                ! Check with converge criterion
                if ((sqrt(dot_product(xv - xv_old, xv - xv_old)) / sqrt(dot_product(xv, xv))) < tol) then
                    exit
                end if
            end do
            ! Give warning if loop did not converge
            if (niter > niter_max) then
                print *, 'WARNING: mode', i, 'did not converge within', niter_max, 'iterations.'
            end if
            ! Calculate eigenvector D
            dmat(:, i) = xv/rp
            ! Calculate Eigenvalue
            lambda(i) = dot_product(xv, yv_old)/(rp**2)
            omega(i) = sqrt(lambda(i))
            print *, i, lambda(i), omega(i), omega(i)/(2.0_wp*acos(-1.0_wp))
        end do

        ! Plot the eigenmodes
        ! Calculate length - only works for specific problems
        len_model = maxval(x(:,1)) - minval(x(:,1))
        ! Plot certain eigenmodes: here we choose 3
        do i = 1, 3
            ! Scale the model, so its easy to observe
            ! Scale it to 0.1 * length of model each time
            ! Dividing by the absolute maximum value of each modes eigenvector
            scale_mode = 0.1_wp * len_model/(maxval(abs(dmat(:, i))))
            ! Time vectors:
            ! Total time for animation
            tvec(1) = 2.0_wp*(2.0_wp*pi/omega(i))
            ! Time between each time instance
            tvec(2) = (2.0_wp*pi/omega(i))/30.0_wp
            call plotmatlabeig('Mode', omega(i), scale_mode*dmat(:, i), tvec)
        end do
    end subroutine eigen
!
!--------------------------------------------------------------------------------------------------
!
    subroutine compliance

        !! This subroutine calculates compliance

        use fedata

        real(wp) :: c

        c = dot_product(p, d)
        write (*, '("Compliance C = p^T d = ", es15.8)') c        
        open (20, file='compliance.dat', position='append')
        write (20, '(i8, 1x, i8, 1x, es20.10)') ne, neqn, c
        close (20)

    end subroutine compliance


!
!--------------------------------------------------------------------------------------------------
!
    subroutine buildload

        !! This subroutine builds the global load vector

        use fedata
        use plane42rectskewd
        
! Hint for continuum elements:

        integer :: i, j, e, nen, idof, eface
        real(wp) :: fe, thk
        integer, dimension(mdim) :: edof
        real(wp), dimension(mdim) :: xe
        real(wp), dimension(mdim) :: re

        ! Build load vector
        p(1:neqn) = 0
        do i = 1, np
            select case(int(loads(i, 1)))
            case( 1 )
            	! Build nodal load contribution
                idof = int(2*(loads(i,2)-1) + loads(i,3))
                p(idof) = p(idof) + loads(i, 4)
            case( 2 )
            	! Build uniformly distributed surface (pressure) load contribution
                e = int(loads(i, 2))
                eface = int(loads(i,3))
                fe    = loads(i,4)
                thk   = mprop(element(e)%mat)%thk
                nen   = element(e)%numnode

                do j = 1, nen
                    xe(2*j-1) = x(element(e)%ix(j),1)
                    xe(2*j  ) = x(element(e)%ix(j),2)
                    edof(2*j-1) = 2 * element(e)%ix(j) - 1
                    edof(2*j)   = 2 * element(e)%ix(j)
                end do
                call plane42rect_re(xe, eface, fe, thk, re)
                p(edof(1: 2*nen)) = p(edof(1: 2*nen)) + re(1:2*nen)
            case default
                print *, 'ERROR in fea/buildload 2'
                print *, 'Load type not known'
                stop
            end select
        end do
    end subroutine buildload
!
!--------------------------------------------------------------------------------------------------
!
    subroutine buildstiff(D_i)

        !! This subroutine builds the global stiffness matrix from
        !! the local element stiffness matrices

        use fedata
        use link1
        use plane42rectskewd

        integer :: e, i, j
        integer :: nen
! Hint for system matrix in band form:
        integer :: irow, icol
        integer, dimension(mdim) :: edof
        real(wp), dimension(mdim) :: xe
        real(wp), dimension(mdim, mdim) :: ke
        real(wp), intent(in) :: D_i(:)
! Hint for modal analysis:
        real(wp), dimension(mdim, mdim) :: me
        real(wp) :: young, area
! Hint for modal analysis and continuum elements:
        real(wp) :: nu, dens, thk, de(8)

        ! Reset stiffness matrix
        kmat = 0
        !if (.not. banded) then
        !    kmat = 0
        !else
        !    kmat = 0
        !end if

        do e = 1, ne

            ! Find coordinates and degrees of freedom
            nen = element(e)%numnode
            do i = 1, nen
                xe(2*i-1) = x(element(e)%ix(i),1)
                xe(2*i  ) = x(element(e)%ix(i),2)
                edof(2*i-1) = 2 * element(e)%ix(i) - 1
                edof(2*i)   = 2 * element(e)%ix(i)
            end do

            de(1:2*nen) = D_i(edof(1:2*nen))

            ! Gather material properties and find element stiffness matrix
            select case( element(e)%id )
            case( 1 )
                young = mprop(element(e)%mat)%young
                area  = mprop(element(e)%mat)%area
                call link1_ke(xe(1:4), young, area, ke(1:4,1:4), de(1:4))
            case( 2 )
                young = mprop(element(e)%mat)%young
                nu = mprop(element(e)%mat)%nu
                thk = mprop(element(e)%mat)%thk
                dens = mprop(element(e)%mat)%dens
                call plane42rect_ke(xe, young, nu, thk, ke, dens, de)
            end select

            ! Assemble into global matrix
            if (.not. banded) then
                do i = 1, 2*nen
                    do j = 1, 2*nen
                        kmat(edof(i), edof(j)) = kmat(edof(i), edof(j)) + ke(i, j)
                    end do
                end do
! Hint: Can you eliminate the loops above by using a different Fortran array syntax?
            else
                do i = 1, 2*nen
                    do j = 1, 2*nen
                    if (edof(j) >= edof(i)) then
                        kmat(edof(j)-edof(i)+1, edof(i)) = kmat(edof(j)-edof(i)+1, edof(i)) + ke(i, j)
                    end if
                    end do
                end do
            end if  
        end do

        
    end subroutine buildstiff
!
!--------------------------------------------------------------------------------------------------
!
    subroutine mmul(invector, outvector)

        !! This subroutine multiplicates the mass matrix and eigenvectors

        use fedata

! Declaring input and output vectors
        real(wp), dimension(:), intent(in) :: invector
        real(wp), dimension(:), intent(out) :: outvector
! Declaring necessary integers for loops        
        integer :: e, i, j, nen
        integer, dimension(mdim) :: edof
        real(wp), dimension(mdim, mdim) :: me

        ! Resetting the outvector
        outvector = 0.0_wp
        do e = 1, ne
            ! Find number of nodes in a given element
            nen = element(e)%numnode
            ! Iterate through nodes in element
            do i = 1, nen
                ! Element degree of freedom, 
                edof(2*i-1) = 2 * element(e)%ix(i) - 1
                edof(2*i)   = 2 * element(e)%ix(i)
            end do
            ! Adding the different element products together
            outvector(edof(1:2*nen)) = outvector(edof(1:2*nen)) + matmul(me_all(1:2*nen, 1:2*nen, e), invector(edof(1:2*nen)))
        end do

    end subroutine mmul
!
!--------------------------------------------------------------------------------------------------
!
    subroutine enforce

        !! This subroutine enforces the support boundary conditions

        use fedata

        integer :: i, idof, k, r
        real(wp) :: penal

        ! Correct for supports
        if (.not. banded) then
                if (.not. penalty) then
                    do i = 1, nb
                        idof = int(2*(bound(i,1)-1) + bound(i,2))
                        p(1:neqn) = p(1:neqn) - kmat(1:neqn, idof) * bound(i, 3)
                        p(idof) = bound(i, 3)
                        kmat(1:neqn, idof) = 0
                        kmat(idof, 1:neqn) = 0
                        kmat(idof, idof) = 1
                end do
            else
                penal = penalty_fac*maxval(kmat)
                do i = 1, nb
                    idof = int(2*(bound(i,1)-1) + bound(i,2))
                    kmat(idof, idof) = kmat(idof, idof) + penal
                    p(idof) = penal * bound(i, 3)
                end do
            end if
        else
            if (.not. penalty) then
                do i = 1, nb
                    idof = int(2*(bound(i,1)-1) + bound(i,2))

                    do k = (idof-min(idof-1, bw-1)), (idof-1)
                        P(k) = P(k) - kmat(idof+1-k, k) * bound(i, 3)
                        kmat(idof+1-k, k) = 0
                    end do
                    
                    do r = 2, min(bw, neqn - idof + 1)
                        P(idof+r-1) = P(idof+r-1) - kmat(r, idof) * bound(i, 3)
                        kmat(r, idof) = 0
                    end do

                    p(idof) = bound(i, 3)
                    kmat(1, idof) = 1
                end do
            else
                penal = penalty_fac*maxval(kmat)
                do i = 1, nb
                    idof = int(2*(bound(i,1)-1) + bound(i,2))
                    kmat(1, idof) = kmat(1, idof) + penal
                    p(idof) = penal * bound(i, 3)
                end do
            end if
        end if
    end subroutine enforce
!
!--------------------------------------------------------------------------------------------------
!
    subroutine enforce_NR

        !! This subroutine enforces the support boundary conditions

        use fedata

        integer :: i, idof, k, r
        real(wp) :: penal

        ! Correct for supports
        if (.not. banded) then
                if (.not. penalty) then
                    do i = 1, nb
                        idof = int(2*(bound(i,1)-1) + bound(i,2))
                        ! p(1:neqn) = p(1:neqn) - kmat(1:neqn, idof) * bound(i, 3)
                        ! p(idof) = bound(i, 3)
                        kmat(1:neqn, idof) = 0
                        kmat(idof, 1:neqn) = 0
                        kmat(idof, idof) = 1
                end do
            else
                penal = penalty_fac*maxval(kmat)
                do i = 1, nb
                    idof = int(2*(bound(i,1)-1) + bound(i,2))
                    kmat(idof, idof) = kmat(idof, idof) + penal
                    ! p(idof) = penal * bound(i, 3)
                end do
            end if
        else
            if (.not. penalty) then
                do i = 1, nb
                    idof = int(2*(bound(i,1)-1) + bound(i,2))

                    do k = (idof-min(idof-1, bw-1)), (idof-1)
                        ! P(k) = P(k) - kmat(idof+1-k, k) * bound(i, 3)
                        kmat(idof+1-k, k) = 0
                    end do
                    
                    do r = 2, min(bw, neqn - idof + 1)
                        ! P(idof+r-1) = P(idof+r-1) - kmat(r, idof) * bound(i, 3)
                        kmat(r, idof) = 0
                    end do

                    ! p(idof) = bound(i, 3)
                    kmat(1, idof) = 1
                end do
            else
                penal = penalty_fac*maxval(kmat)
                do i = 1, nb
                    idof = int(2*(bound(i,1)-1) + bound(i,2))
                    kmat(1, idof) = kmat(1, idof) + penal
                    ! p(idof) = penal * bound(i, 3)
                end do
            end if
        end if
    end subroutine enforce_NR
!
!--------------------------------------------------------------------------------------------------
!
    subroutine recover_NR

        !! This subroutine recovers the element stress, element strain,
        !! and nodal reaction forces

        use fedata
        use link1
        use plane42rectskewd

        integer :: e, i, nen
        integer :: edof(mdim)
        real(wp) :: delx, dely, delv, delu, l0, l1, link_fac
        real(wp), dimension(mdim) :: xe, de
        real(wp), dimension(mdim, mdim) :: ke
        real(wp) :: young, area, R_int(8)
! Hint for continuum elements:
        real(wp):: nu, dens, thk, sigma_vm, sigma_1, sigma_2, psi
        real(wp), dimension(3) :: estrain, estress
        real(wp), dimension(mdim, mdim) :: me

        ! Reset force vector
        p = 0

        do e = 1, ne

            ! Find coordinates etc...
            nen = element(e)%numnode
            do i = 1,nen
                xe(2*i-1) = x(element(e)%ix(i), 1)
                xe(2*i)   = x(element(e)%ix(i), 2)
                edof(2*i-1) = 2 * element(e)%ix(i) - 1
                edof(2*i)   = 2 * element(e)%ix(i)
                de(2*i-1) = d(edof(2*i-1))
                de(2*i)   = d(edof(2*i))
            end do

            ! Find stress and strain
            select case( element(e)%id )
            case( 1 )
                young = mprop(element(e)%mat)%young
                area  = mprop(element(e)%mat)%area
                call link1_residual(xe(1:4), young, area, de(1:4), R_int(1:4))
                p(edof(1:2*nen)) = p(edof(1:2*nen)) + R_int(1:2*nen)
                call link1_ss(xe(1:4), de(1:4), young, estress, estrain)
                ! Initital Rod length
                delx = xe(3) - xe(1)
                dely = xe(4) - xe(2)
                l0 = sqrt((delx**2) + (dely**2))
                ! New rod length
                delu = de(3) - de(1)
                delv = de(4) - de(2)
                l1 = sqrt((delx+delu)**2 + (dely+delv)**2)
                ! Jacobian/factor between Piola-Kirschoff stress and physical stress
                link_fac = L1/L0
                stress(e, 1:3) = estress * link_fac
                strain(e, 1:3) = estrain
            case( 2 )
                young = mprop(element(e)%mat)%young
                nu = mprop(element(e)%mat)%nu
                thk = mprop(element(e)%mat)%thk
                dens = mprop(element(e)%mat)%dens
                ! Retrive R_int
                call plane42rect_residual(xe, young, nu, thk, dens, R_int, de)
                    
                ! Compute the internal forces
                p(edof(1:2*nen)) = p(edof(1:2*nen)) + R_int(1:2*nen)

                call plane42rect_ss(xe, de, young, nu, estress, estrain, 0.0_wp, 0.0_wp)

                ! Set strain and stress for the element
                stress(e, 1:3) = estress
                strain(e, 1:3) = estrain

                ! Von mises
                sigma_vm = sqrt((estress(1)**2) + (estress(2)**2) - (estress(1)*estress(2)) + 3*(estress(3)**2))
                ! Sigma 1
                sigma_1 = 0.5 * (estress(1) + estress(2))+sqrt(((estress(1)-estress(2))/2)**2 + (estress(3)**2))
                ! Sigma 2
                sigma_2 = 0.5 * (estress(1) + estress(2))-sqrt(((estress(1)-estress(2))/2)**2 + (estress(3)**2))
                ! Angle
                psi = atan2(((-2*estress(3))), ((estress(1)-estress(2))))/2.0_wp

                stress_eq(e, 1) = sigma_vm
                stress_eq(e, 2) = sigma_1
                stress_eq(e, 3) = sigma_2
                stress_eq(e, 4) = psi
            end select
        end do
    end subroutine recover_NR
!
!--------------------------------------------------------------------------------------------------
!
    subroutine recover

        !! This subroutine recovers the element stress, element strain,
        !! and nodal reaction forces

        use fedata
        use link1
        use plane42rectskewd

        integer :: e, i, nen
        integer :: edof(mdim)
        real(wp), dimension(mdim) :: xe, de
        real(wp), dimension(mdim, mdim) :: ke
        real(wp) :: young, area
! Hint for continuum elements:
        real(wp):: nu, dens, thk, sigma_vm, sigma_1, sigma_2, psi
        real(wp), dimension(3) :: estrain, estress
        real(wp), dimension(mdim, mdim) :: me

        ! Reset force vector
        p = 0

        do e = 1, ne

            ! Find coordinates etc...
            nen = element(e)%numnode
            do i = 1,nen
                xe(2*i-1) = x(element(e)%ix(i), 1)
                xe(2*i)   = x(element(e)%ix(i), 2)
                edof(2*i-1) = 2 * element(e)%ix(i) - 1
                edof(2*i)   = 2 * element(e)%ix(i)
                de(2*i-1) = d(edof(2*i-1))
                de(2*i)   = d(edof(2*i))
            end do
        
            ! Find stress and strain
            select case( element(e)%id )
            case( 1 )
                young = mprop(element(e)%mat)%young
                area  = mprop(element(e)%mat)%area
                call link1_ke(xe, young, area, ke, de)
                p(edof(1:2*nen)) = p(edof(1:2*nen)) + matmul(ke(1:2*nen,1:2*nen), de(1:2*nen))
                call link1_ss(xe(1:4), de(1:4), young, estress, estrain)
                stress(e, 1:3) = estress
                strain(e, 1:3) = estrain
                case( 2 )
                    young = mprop(element(e)%mat)%young
                    nu = mprop(element(e)%mat)%nu
                    thk = mprop(element(e)%mat)%thk
                    dens = mprop(element(e)%mat)%dens
                    call plane42rect_ke(xe, young, nu, thk, ke, dens, me)
                    p(edof(1:2*nen)) = p(edof(1:2*nen)) + matmul(ke(1:2*nen,1:2*nen), de(1:2*nen))
                    call plane42rect_ss(xe, de, young, nu, estress, estrain, 0.0_wp, 0.0_wp)
                    stress(e, 1:3) = estress
                    strain(e, 1:3) = estrain

                    ! Von mises
                    sigma_vm = sqrt((estress(1)**2) + (estress(2)**2) - (estress(1)*estress(2)) + 3*(estress(3)**2))
                    ! Sigma 1
                    sigma_1 = 0.5 * (estress(1) + estress(2))+sqrt(((estress(1)-estress(2))/2)**2 + (estress(3)**2))
                    ! Sigma 2
                    sigma_2 = 0.5 * (estress(1) + estress(2))-sqrt(((estress(1)-estress(2))/2)**2 + (estress(3)**2))
                    ! Angle
                    psi = atan2(((-2*estress(3))), ((estress(1)-estress(2))))/2.0_wp

                    stress_eq(e, 1) = sigma_vm
                    stress_eq(e, 2) = sigma_1
                    stress_eq(e, 3) = sigma_2
                    stress_eq(e, 4) = psi
            end select
        end do
    end subroutine recover


end module fea
