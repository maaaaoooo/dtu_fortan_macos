module link1

    !! This module contains subroutines specific to the link1 element 
    !!        
    !! The link1 element has 2 nodes. Each node has 2 degrees-of-freedom,
    !! namely, displacement along the x- and y-coordinate directions.
    !!
    !!             o N2
    !!            /
    !!           / E1
    !!          /
    !!         o N1
    !!
    !! `N1` = element node 1  
    !! `N2` = element node 2  
    !! `E1` = element edge 1
    use types
    implicit none
    save
    
    private
    public :: link1_ke, link1_ss, link1_shape, link1_residual

contains

    subroutine link1_ke(xe, young, area, ke, de)

        !! This subroutine constructs the stiffness matrix for
        !! a truss element

        real(wp), intent(in) :: young
            !! Young's Modulus for this element
        real(wp), intent(in) :: area
            !! Cross-sectional area of this element
        real(wp), dimension(:), intent(in) :: xe, de
            !! Nodal coordinate of this element in undeformed configuration
            !!
            !! * `xe(1)` = \(x\)-coordinate of element node 1
            !! * `xe(2)` = \(y\)-coordinate of element node 1
            !! * `xe(3)` = \(x\)-coordinate of element node 2
            !! * `xe(4)` = \(y\)-coordinate of element node 2
            !!
            !! See also [[link1]]
        real(wp), dimension(:,:), intent(out) :: ke
            !! Element stiffness matrix

        real(wp) :: delx, dely, l0, delx2, dely2, delxy, coef, B_coef
        real(wp) :: BL_0(4), BL_d(4), NL_G, Kg(4, 4)
        real(wp) :: KL_sigma(4, 4), KL_0(4, 4), KL_d(4,4), KL_d1(4, 4), KL_d2(4, 4), KL_d3(4, 4)
        real(wp) :: estrain(3), estress(3)

        ! Bar coordinates
        delx = xe(3) - xe(1)
        dely = xe(4) - xe(2)
        delx2 = delx * delx
        dely2 = dely * dely
        ! Length of element
        l0 = sqrt(delx2 + dely2)
        B_coef = (1/l0**2)
        
        call link1_shape(xe, young, de, BL_0, BL_d)
        call link1_ss(xe, de, young, estress, estrain)

        NL_G = area * estress(1)

        ! Building the Stress stiffness element matrix
        Kg = 0.0_wp
        Kg(1,1) =  1.0_wp
        Kg(1,3) = -1.0_wp
        Kg(2,2) =  1.0_wp
        Kg(2,4) = -1.0_wp
        Kg(3,1) = -1.0_wp
        Kg(3,3) =  1.0_wp
        Kg(4,2) = -1.0_wp
        Kg(4,4) =  1.0_wp

        KL_sigma = B_coef * Kg * NL_G * l0

        ! Initial linear stiffnes, spread to make matrix (matmul only works on matrices)
        KL_0 = area * young * l0 * spread(BL_0, 2, 4) * spread(BL_0, 1, 4)

        ! Displacement stiffness
        KL_d1 = area * young * l0 * spread(BL_0, 2, 4) * spread(BL_d, 1, 4)
        KL_d2 = area * young * l0 * spread(BL_d, 2, 4) * spread(BL_0, 1, 4)
        KL_d3 = area * young * l0 * spread(BL_d, 2, 4) * spread(BL_d, 1, 4)
        KL_d = KL_d1 + KL_d2 + KL_d3

        ke = KL_sigma + KL_0 + KL_d
    end subroutine link1_ke
!
!--------------------------------------------------------------------------------------------------
!

    subroutine link1_shape(xe, young, de, BL_0, BL_d)

        !! This subroutine constructs the stiffness matrix for
        !! a truss element

        real(wp), intent(in) :: young
            !! Young's Modulus for this element
            !! Cross-sectional area of this element
        real(wp), dimension(:), intent(in) :: xe, de
            !! Nodal coordinate of this element in undeformed configuration
            !!
            !! * `xe(1)` = \(x\)-coordinate of element node 1
            !! * `xe(2)` = \(y\)-coordinate of element node 1
            !! * `xe(3)` = \(x\)-coordinate of element node 2
            !! * `xe(4)` = \(y\)-coordinate of element node 2
            !!
            !! See also [[link1]]
        real(wp), dimension(4), intent(out) :: BL_0(4), BL_d(4)
            !! Element stiffness matrix

        real(wp) :: delx, dely, l0, delx2, dely2, delxy, coef, B_coef, delu, delv
        
        ! Bar coordinates
        delx = xe(3) - xe(1)
        dely = xe(4) - xe(2)
        delx2 = delx * delx
        dely2 = dely * dely
        delxy = delx * dely
        ! Change in element displacement
        delu = de(3) - de(1)
        delv = de(4) - de(2)
        ! Length of element
        l0 = sqrt(delx2 + dely2)
        B_coef = (1/l0**2)
        ! B_0 - matrix/vector
        BL_0(1) = -delx
        BL_0(2) = -dely
        BL_0(3) = delx
        BL_0(4) = dely
        BL_0    = BL_0 * B_coef
        ! B_d - matrix/vector
        BL_d(1) = -delu
        BL_d(2) = -delv
        BL_d(3) = delu
        BL_d(4) = delv
        BL_d    = BL_d * B_coef

       
    end subroutine link1_shape
!
!--------------------------------------------------------------------------------------------------
!
    subroutine link1_residual(xe, young, area, de, RL_int)

        !! This subroutine constructs the stiffness matrix for
        !! a truss element

        real(wp), intent(in) :: young
            !! Young's Modulus for this element
        real(wp), intent(in) :: area
            !! Cross-sectional area of this element
        real(wp), dimension(:), intent(in) :: xe, de
            !! Nodal coordinate of this element in undeformed configuration
            !!
            !! * `xe(1)` = \(x\)-coordinate of element node 1
            !! * `xe(2)` = \(y\)-coordinate of element node 1
            !! * `xe(3)` = \(x\)-coordinate of element node 2
            !! * `xe(4)` = \(y\)-coordinate of element node 2
            !!
            !! See also [[link1]]
        real(wp), dimension(:), intent(out) :: RL_int
            !! Element stiffness matrix
        real(wp) :: BL_0(4), BL_d(4), BL_strek(4)
        real(wp) :: delx, dely, l0, delx2, dely2, delxy, coef, B_coef, NL_G, sigmaL_G
        real(wp) :: estrain(3), estress(3)
        
        ! Bar coordinates, l0
        delx = xe(3) - xe(1)
        dely = xe(4) - xe(2)
        delx2 = delx * delx
        dely2 = dely * dely
        l0 = sqrt(delx2 + dely2)

        call link1_shape(xe, young, de, BL_0, BL_d)

        ! Non-linear displacement vector
        BL_strek = BL_0 + BL_d

        call link1_ss(xe, de, young, estress, estrain)

        NL_G = area * estress(1)
        RL_int = BL_strek * NL_G * l0

       
    end subroutine link1_residual



!
!--------------------------------------------------------------------------------------------------
!
    subroutine link1_ss(xe, de, young, estress, estrain)

        !! This subrotuine constructs the element stress and strain

        real(wp), intent(in) :: young
            !! Young's Modulus of this element
        real(wp), dimension(:), intent(in) :: xe
            !! Nodal coordinate of this element in undeformed configuration (see alse [[link1_ke]])
        real(wp), dimension(:), intent(in) :: de
            !! Displacement field
            !!
            !! * de(1) = displacement along x-axis of element node 1
            !! * de(2) = displacement along y-axis of element node 1
            !! * de(3) = displacement along x-axis of element node 2
            !! * de(4) = displacement along y-axis of element node 2
        real(wp), dimension(:), intent(out) :: estress
            !! Element stress
            !!
            !! * estress(1) = stress on section perpendicular to element axis
            !! * estress(2:) = unused
        real(wp), dimension(:), intent(out) :: estrain
            !! Element strain
            !!
            !! * estrain(1) = strain measured along element axis
            !! * estrain(2:) = unused
        real(wp) :: delx, dely, l0, delx2, dely2, delu, delv, BL_0(4), BL_d(4), BL_strek(4)

        delx = xe(3) - xe(1)
        dely = xe(4) - xe(2)
        delx2 = delx * delx
        dely2 = dely * dely
        l0 = sqrt(delx2 + dely2)

        call link1_shape(xe, young, de, BL_0, BL_d)

        BL_strek = BL_0 + 0.5_wp * BL_d

        estrain(1) = dot_product(BL_strek, de)
        estrain(2:3) = 0
        estress(1) = young * estrain(1)
        estress(2:3) = 0
    end subroutine link1_ss

end module link1
