module plane42rectskewd

    !! This module contains subroutines specific to the plane42 element 
    !!        
    !! The plane42 element has 4 nodes. Each node has 2 degrees-of-freedom,
    !! namely, displacement along the \(x\)- and \(y\)-coordinate directions.
    !!
    !! The nodes are numbered counter-clockwise as indicated below. The
    !! figure also shows how the element edges are labelled. For example,
    !! edge 1 is the edge between element node 1 and 2.
    !!
    !!       N4    E3    N3
    !!          o------o 
    !!          |      |
    !!       E4 |      | E2
    !!          |      |
    !!          o------o
    !!       N1    E1    N2
    !!             
    !!
    !! `N1` = element node 1, `N2` = element node 2, etc  
    !! `E1` = element face 1, `E2` = element face 2, etc  
    
    use types
    implicit none
    save
    
    private
    public :: plane42rect_ke, plane42rect_re, plane42rect_ss, plane42rect_residual

contains
    subroutine plane42rect_shape(ex, ey, xi, eta, n, B_0, J_det, J, de, B_L, A, G)
        implicit none

        real(wp), intent(in) :: ex(4), ey(4), xi, eta
        real(wp), dimension(:), intent(in)  :: de
        real(wp), intent(out) :: J_det, J(2, 2), n(2,8), G(4, 8), A(3, 4)
        real(wp), intent(out) :: B_0(3, 8), B_L(3, 8)

        real(wp) :: N_thilde(4, 8), L(3, 4), Gamma(2, 2), Gamma_thilde(4, 4), gi(4, 2, 4), thilde(4, 8)
        real(wp) :: xi_i(4) = [-1.0_wp, 1.0_wp, 1.0_wp, -1.0_wp]
        real(wp) :: eta_i(4) = [-1.0_wp, -1.0_wp, 1.0_wp, 1.0_wp]
        real(wp) :: dNdxi(4), dNdeta(4), theta(4), dNdx(4), dNdy(4)
        integer :: i
        
        ! Defined in (8.6) in courese notes
        L = 0.0_wp
        L(1, 1) = 1
        L(2, 4) = 1
        L(3,2) = 1
        L(3,3) = 1

        ! Resetting values
        n = 0.0_wp
        N_thilde = 0.0_wp
        gi = 0.0_wp
        theta = 0.0_wp

        ! Building the N_thilde and n matrices given in DAY8, the G-matrix and the A-matrix
        do i = 1, 4
            dNdxi(i) = 0.25_wp * xi_i(i) * (1 + eta_i(i) * eta)
            dNdeta(i) = 0.25_wp * eta_i(i) * (1 + xi_i(i) * xi)
            N_thilde(1, 2*i-1) = dNdxi(i)
            N_thilde(2, 2*i-1) = dNdeta(i)
            N_thilde(3, 2*i) = dNdxi(i)
            N_thilde(4, 2*i) = dNdeta(i)
            n(1, 2*i-1) = 0.25_wp * (1+xi_i(i)*xi)*(1+eta_i(i)*eta)
            n(2, 2*i) = 0.25_wp * (1+xi_i(i)*xi)*(1+eta_i(i)*eta)
        end do

        ! Defining the Jacobi matrix
        J(1, 1) = sum(dNdxi * ex)
        J(2, 1) = sum(dNdeta * ex)
        J(1, 2) = sum(dNdxi * ey)
        J(2, 2) = sum(dNdeta * ey)

        ! Defining the Jacobi determinant and the gamma (inverted Jacobi)
        J_det = J(1, 1) * J(2, 2) - J(2, 1) * J(1, 2)
        Gamma(1, 1) = J(2, 2) / J_det
        Gamma(2, 1) = -J(2, 1) / J_det
        Gamma(1, 2) = -J(1, 2) / J_det
        Gamma(2, 2) = J(1, 1) / J_det

        ! Defining Gamma_thilde
        Gamma_thilde = 0.0_wp
        Gamma_thilde(1:2, 1:2) = Gamma
        Gamma_thilde(3:4, 3:4) = Gamma

        ! Set up G-matrix, ((4x2)x4) = (4x8) which is defined in global coordinates
        do i = 1, 4
            ! Transforming dNdxi and dNdeta to global coordinates with Gamma, the inverse of the Jacobian
            dNdx(i) = Gamma(1,1)*dNdxi(i) + Gamma(1,2)*dNdeta(i)
            dNdy(i) = Gamma(2,1)*dNdxi(i) + Gamma(2,2)*dNdeta(i)
            ! Defining the pattern for G for each of the 4 'lists'
            G(1, 2*i-1) = dNdx(i)
            G(1, 2*i) = 0.0_wp
            G(2, 2*i-1) = 0.0_wp
            G(2, 2*i) = dNdx(i)
            G(3, 2*i-1) = dNdy(i)
            G(3, 2*i) = 0.0_wp
            G(4, 2*i-1) = 0.0_wp
            G(4, 2*i) = dNdy(i)
        end do

        ! Calculate theta-vector
        theta = matmul(G, de)

        ! Defining the A-matrix
        A(1, :) = [theta(1), theta(2), 0.0_wp, 0.0_wp]
        A(2, :) = [0.0_wp, 0.0_wp, theta(3), theta(4)]
        A(3, :) = [theta(3), theta(4), theta(1), theta(2)]

        ! Splitting multiplication up
        thilde = matmul(Gamma_thilde, N_thilde)
        B_0 = matmul(L, thilde)
        B_L = matmul(A, G)

    end subroutine plane42rect_shape
!
!--------------------------------------------------------------------------------------------------
!

    subroutine plane42rect_ke(xe, young, nu, thk, ke, dens, de)

        !! This subroutine constructs the stiffness matrix for
        !! a rectangular 4-noded quad element.
        real(wp), intent(in) :: young
            !! Young's Modulus for this element
        real(wp), intent(in) :: nu
            !! Poisson's Ratio for this element
        real(wp), intent(in) :: thk
            !! Thickness of this element
        real(wp), intent(in) :: dens
            !! Density of this element
        real(wp), dimension(:), intent(in) :: xe
            !! Nodal coordinates of this element in undeformed configuration
            !!
            !! * `xe(1:2)` = \((x,y)\)-coordinates of element node 1
            !! * `xe(3:4)` = \((x,y)\)-coordinates of element node 1
            !! * `xe(5:6)` = \((x,y)\)-coordinates of element node 2
            !! * `xe(7:8)` = \((x,y)\)-coordinates of element node 2
            !!
            !! See also [[plane42rect]]
        real(wp), dimension(:,:), intent(out) :: ke
        !real(wp), dimension(:,:), intent(out) :: me
        real(wp), intent(in) :: de(8)
            ! Element displacement
        real(wp) :: cmat(3,3), fact
        real(wp), parameter :: gauss_points(2) = [-1.0_wp/sqrt(3.0_wp), 1.0_wp/sqrt(3.0_wp)]
        real(wp), parameter :: gauss_weight(2) = [1.0_wp, 1.0_wp]
        real(wp) :: ex(4), ey(4), estress(3)
        real(wp) :: B_0(3, 8), J_det, J(2, 2), n(2, 8), CB(3, 8), ke_sigma(8, 8), ke_0(8,8), M(4, 4), I_mat(2, 2)
        real(wp) :: B_L(3,8), A(3,4), G(4,8), AG(4, 8), B_strek(3, 8)
        integer :: i, y, n_g

        real(wp) :: xi, eta, estrain(3)

        ! Resetting element stiffness matrix
        ke = 0.0_wp

        ! build constitutive matrix (plane stress)
        cmat = 0.0_wp
        fact = young/(1-nu**2)
        cmat(1,1) = fact
        cmat(1,2) = fact*nu
        cmat(2,1) = fact*nu
        cmat(2,2) = fact
        cmat(3,3) = fact*(1-nu)/2

        ! Gaus-points, 2*n_g - 1 = p, p = 2 => n_g >= 1.5 => n_g = 2
        n_g = 2
        ! Picking out the x and y coordinates, they are every other term each
        ex = xe(1::2)
        ey = xe(2::2)

        ! Assembling the (2x2) identity matrix
        I_mat = 0.0_wp
        I_mat(1, 1) = 1.0_wp
        I_mat(2, 2) = 1.0_wp
        
        ! Double loop to calculate element stiffness matrix
        do i = 1, n_g
            ! y because fortran doesnt care about capitol letters
            do y = 1, n_g
                ! Pick out xi and eta for the given gauss point
                xi = gauss_points(i)
                eta = gauss_points(y)
                ! Call shape function to retrieve B_0, J_det and J
                call plane42rect_shape(ex, ey, xi, eta, n, B_0, J_det, J, de, B_L, A, G)
                ! Call stress/strain-function
                call plane42rect_ss(xe, de, young, nu, estress, estrain, xi, eta)
                ! Assembling the M-matrix
                M(1:2,1:2) = estress(1) * I_mat
                M(3:4,1:2) = estress(3) * I_mat
                M(1:2,3:4) = estress(3) * I_mat
                M(3:4,3:4) = estress(2) * I_mat

                ! Splitting up matmul because of potential stack overflow problem
                B_strek = B_0 + B_L
                CB = matmul(cmat, B_strek)
                AG = matmul(M, G)

                ! Calculate the element stiffness matrix
                ke_0 = gauss_weight(i)*gauss_weight(y)*thk*matmul(transpose(B_strek), CB)*J_det
                ke_sigma = gauss_weight(i)*gauss_weight(y)*thk*matmul(transpose(G), AG)*J_det
                ke = ke + ke_0 + ke_sigma
            end do
        end do

    end subroutine plane42rect_ke
!
!--------------------------------------------------------------------------------------------------
!
    subroutine plane42rect_residual(xe, young, nu, thk, dens, R_int, de)

                !! This subroutine constructs the stiffness matrix for
        !! a rectangular 4-noded quad element.
        real(wp), intent(in) :: young
            !! Young's Modulus for this element
        real(wp), intent(in) :: nu
            !! Poisson's Ratio for this element
        real(wp), intent(in) :: thk
            !! Thickness of this element
        real(wp), intent(in) :: dens
            !! Density of this element
        real(wp), dimension(:), intent(in) :: xe
            !! Nodal coordinates of this element in undeformed configuration
            !!
            !! * `xe(1:2)` = \((x,y)\)-coordinates of element node 1
            !! * `xe(3:4)` = \((x,y)\)-coordinates of element node 1
            !! * `xe(5:6)` = \((x,y)\)-coordinates of element node 2
            !! * `xe(7:8)` = \((x,y)\)-coordinates of element node 2
            !!
            !! See also [[plane42rect]]
        real(wp), intent(in) :: de(8)
        real(wp), intent(out) :: R_int(8)
        !real(wp), dimension(:,:), intent(out) :: me
        real(wp) :: cmat(3,3), fact
        real(wp), parameter :: gauss_points(2) = [-1.0_wp/sqrt(3.0_wp), 1.0_wp/sqrt(3.0_wp)]
        real(wp), parameter :: gauss_weight(2) = [1.0_wp, 1.0_wp]
        real(wp) :: ex(4), ey(4), estress(3)
        real(wp) :: B_0(3, 8), J_det, J(2, 2), n(2, 8), CB(3, 8), ke_sigma(8, 8), ke_0(8,8), M(4, 4), I_mat(2, 2)
        real(wp) :: B_L(3,8), A(3,4), G(4,8), AG(4, 8), B_strek(3, 8)
        integer :: i, y, n_g
        real(wp) :: xi, eta, estrain(3)

        ! Resetting Residual
        R_int = 0.0_wp

        ! build constitutive matrix (plane stress)
        cmat = 0.0_wp
        fact = young/(1-nu**2)
        cmat(1,1) = fact
        cmat(1,2) = fact*nu
        cmat(2,1) = fact*nu
        cmat(2,2) = fact
        cmat(3,3) = fact*(1-nu)/2

        ! Gaus-points, 2*n_g - 1 = p, p = 2 => n_g >= 1.5 => n_g = 2
        n_g = 2
        ! Picking out the x and y coordinates, they are every other term each
        ex = xe(1::2)
        ey = xe(2::2)

        ! Assembling the (2x2) identity matrix
        I_mat = 0.0_wp
        I_mat(1, 1) = 1.0_wp
        I_mat(2, 2) = 1.0_wp
        
        ! Double loop to calculate element stiffness matrix
        do i = 1, n_g

            ! y because fortran doesnt care about capitol letters
            do y = 1, n_g

                ! Pick out xi and eta for the given gauss point
                xi = gauss_points(i)
                eta = gauss_points(y)

                ! Call shape function to retrieve B_0, B_l, J_det and J
                call plane42rect_shape(ex, ey, xi, eta, n, B_0, J_det, J, de, B_L, A, G)

                ! Call stress/strain-function
                call plane42rect_ss(xe, de, young, nu, estress, estrain, xi, eta)

                ! Splitting up matmul because of potential stack overflow problem
                B_strek = B_0 + B_L

                ! Calculating residual
                R_int = R_int + gauss_weight(i)*gauss_weight(y)*thk*matmul(transpose(B_strek), estress)*J_det
            end do
        end do


    end subroutine plane42rect_residual
!
!--------------------------------------------------------------------------------------------------
!
    subroutine plane42rect_re(xe, eface, fe, thk, re)

        !! This subroutine computes the element load vector due
        !! to surface traction (traction is always perpendicular
        !! to element face).
        !! Consistent nodal loads

        integer, intent(in) :: eface
            !! Element face where traction (pressure) is applied

        real(wp), intent(in) :: fe
            !! Value of surface traction (pressure)
        real(wp), intent(in) :: thk
            !! Thickness of this element
        real(wp), dimension(:), intent(in) :: xe
            !! Nodal coordinates of this element in undeformed configuration (see also [[plane42rect_ke]])
        real(wp), intent(out) :: re(8)
            !! Element force vector
            !!
            !! * `re(1:2)` = \((f_x^1, f_y^1)\) force at element node 1 in \(x\)- and y-direction
            !! * `re(3:4)` = \((f_x^2, f_y^2)\) force at element node 1 in \(x\)- and y-direction
            !! * etc...
        real(wp), parameter :: gauss_weight(2) = [1.0_wp, 1.0_wp]
        real(wp) :: ex(4), ey(4)
        real(wp) :: B_0(3, 8), J_det, J(2, 2), J_cal(2), n(2, 8)
        real(wp), parameter :: gauss_points(2) = [-1.0_wp/sqrt(3.0_wp), 1.0_wp/sqrt(3.0_wp)]
        integer :: i
        integer, parameter :: n_g = 2
        real(wp) :: de0(8), B_L(3,8), A(4,8), G(4,8)
        
        de0 = 0.0_wp
        
        ex = xe(1::2)
        ey = xe(2::2)
        J_cal = 0.0_wp
        re = 0.0_wp

        ! Checking which face of the element we are at
        if (eface == 1) then
            ! iterating through Gauss points
            do i = 1, n_g
                call plane42rect_shape(ex, ey, gauss_points(i), -1.0_wp, n, B_0, J_det, J, de0, B_L, A, G)
                ! Defining the J-vector for consistant nodal loads
                J_cal(1) = -J(1, 2)
                J_cal(2) = J(1, 1)
                re = re + gauss_weight(i) * thk * fe * matmul(transpose(n), J_cal)
            end do
        elseif (eface == 2) then
            ! iterating through Gauss points
            do i = 1, n_g
                call plane42rect_shape(ex, ey, 1.0_wp, gauss_points(i), n, B_0, J_det, J, de0, B_L, A, G)
                ! Defining the J-vector for consistant nodal loads
                J_cal(1) = -J(2, 2)
                J_cal(2) = J(2, 1)
                re = re + gauss_weight(i) * thk * fe * matmul(transpose(n), J_cal)
            end do
        elseif (eface == 3) then
            ! iterating through Gauss points
            do i = 1, n_g
                call plane42rect_shape(ex, ey, gauss_points(i), 1.0_wp, n, B_0, J_det, J, de0, B_L, A, G)
                ! Defining the J-vector for consistant nodal loads
                J_cal(1) = J(1, 2)
                J_cal(2) = -J(1, 1)
                re = re + gauss_weight(i) * thk * fe * matmul(transpose(n), J_cal)
            end do
        elseif (eface == 4) then
            ! iterating through Gauss points
            do i = 1, n_g
                call plane42rect_shape(ex, ey, -1.0_wp, gauss_points(i), n, B_0, J_det, J, de0, B_L, A, G)
                ! Defining the J-vector for consistant nodal loads
                J_cal(1) = J(2, 2)
                J_cal(2) = -J(2, 1)
                re = re + gauss_weight(i) * thk * fe * matmul(transpose(n), J_cal)
            end do
        endif
    end subroutine plane42rect_re
!
!--------------------------------------------------------------------------------------------------
!
    subroutine plane42rect_ss(xe, de, young, nu, estress, estrain, xi, eta)

        !! This subrotuine computes the element stress and strain (The location inside the element
        !! where stress and and strain is evaluated, is defined inside the subroutine).

        real(wp), intent(in) :: young
            !! Young's Modulus for this element
        real(wp), intent(in) :: nu 
            !! Poisson's Ratio for this element
        real(wp), dimension(:), intent(in)  :: xe
            !! Nodal coordinates of this element in undeformed configuration (see also [[plane42rect_ke]])
        real(wp), dimension(:), intent(in)  :: de
            !! Displacement field
            !!
            !! * `de(1:2)` = displacement of element node 1 along \(x\)- and \(y\)-axis, respectively
            !! * `de(3:4)` = displacement of element node 2 along \(x\)- and \(y\)-axis, respectively
            !! * etc...
        real(wp), dimension(:), intent(out) :: estress
            !! Stress at a point inside the element
            !!
            !! * `estress(1)` = \(\sigma_{11}\)
            !! * `estress(2)` = \(\sigma_{22}\)
            !! * `estress(3)` = \(\sigma_{12}\)
        real(wp), dimension(:), intent(out) :: estrain
            !! Strain at a point inside the element
            !!
            !! * `estrain(1)` = \(\epsilon_{11}\)
            !! * `estrain(2)` = \(\epsilon_{22}\)
            !! * `estrain(3)` = \(\epsilon_{12}\)
        ! xi and eta
        real(wp), intent(in) :: xi, eta
        ! New variables
        real(wp) :: B_0(3, 8), cmat(3, 3), ex(4), ey(4), n(2, 8), J(2, 2)
        real(wp) :: B_L(3, 8), A(3, 4), G(4, 8), B_prod(3, 8)
        real(wp) :: fact, J_det

        ex = xe(1::2)
        ey = xe(2::2)

        ! Build strain-displacement matrix

        call plane42rect_shape(ex, ey, xi, eta, n, B_0, J_det, J, de, B_L, A, G)

        ! Calculate product for strain calculation
        B_prod = B_0 + 0.5_wp * B_L
        ! Compute element strain
        estrain = matmul(B_prod, de)

        ! Build constitutive matrix (plane stress)
        cmat = 0
        fact = young/(1.0_wp-nu**2)
        cmat(1,1) = fact
        cmat(1,2) = fact*nu
        cmat(2,1) = fact*nu
        cmat(2,2) = fact
        cmat(3,3) = fact*(1.0_wp-nu)/2
        
        ! Compute element stress, still linear material
        estress = matmul(cmat, estrain)

        ! Compute principal stress and direction
        ! Does this in fea.f90 to not change the subroutine

    end subroutine plane42rect_ss

end module plane42rectskewd
