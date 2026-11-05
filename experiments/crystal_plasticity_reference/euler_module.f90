module euler_module
contains
    function euler(phi_1, phi_2, phi_3) result(R)
        implicit none
        real(8), intent(in) :: phi_1, phi_2, phi_3
        real(8) :: R(3,3)
        real(8) :: Theta_1(3,3), Theta_2(3,3), Theta_3(3,3)
        real(8), parameter :: pi = 3.141592653589793
        
        ! Convert degrees to radians
        Theta_1 = reshape([ &
            cos(phi_1), -sin(phi_1), 0.0d0, &
            sin(phi_1), cos(phi_1), 0.0d0, &
            0.0d0, 0.0d0, 1.0d0], [3,3])
            
        Theta_2 = reshape([ &
            cos(phi_2), 0.0d0, sin(phi_2), &
            0.0d0, 1.0d0, 0.0d0, &
            -sin(phi_2), 0.0d0, cos(phi_2)], [3,3])
            
        Theta_3 = RESHAPE ([&
            COS(phi_3), SIN(phi_3), 0.0d0, &
            -SIN(phi_3), COS(phi_3), 0.0d0, &
            0.0d0, 0.0d0, 1.0d0], [3,3])
        
        R = matmul(Theta_3, matmul(Theta_2, Theta_1))
    end function euler
end module euler_module
