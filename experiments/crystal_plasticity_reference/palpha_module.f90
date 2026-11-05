module palpha_module
    use euler_module
    implicit none
contains
    subroutine palpha(alpha, phi_1, phi_2, phi_3, Re, P, tangent, normal)
        integer, intent(in) :: alpha
        real(8), intent(in) :: phi_1, phi_2, phi_3
        real(8), intent(in) :: Re(3,3)
        real(8), intent(out) :: P(3,3), tangent(3), normal(3)
        integer :: mult, a
        real(8) :: s(3), m(3), totalRot(3,3), s_cur(3), m_cur(3)
        
        mult = 1
        a = alpha
        if (alpha > 12) then
            a = alpha - 12
            mult = -1
        end if
        
        select case(a)
        case(1)
            s = [0.0d0, 1.0d0, -1.0d0]
            m = [1.0d0, 1.0d0, 1.0d0]
        case(2)
            s = [-1.0d0, 0.0d0, 1.0d0]
            m = [1.0d0, 1.0d0, 1.0d0]
        case(3)
            s = [1.0d0, -1.0d0, 0.0d0]
            m = [1.0d0, 1.0d0, 1.0d0]
        case(4)
            s = [0.0d0, 1.0d0, -1.0d0]
            m = [-1.0d0, 1.0d0, 1.0d0]
        case(5)
            s = [1.0d0, 0.0d0, 1.0d0]
            m = [-1.0d0, 1.0d0, 1.0d0]
        case(6)
            s = [-1.0d0, -1.0d0, 0.0d0]
            m = [-1.0d0, 1.0d0, 1.0d0]
        case(7)
            s = [0.0d0, 1.0d0, 1.0d0]
            m = [-1.0d0, 1.0d0, -1.0d0]
        case(8)
            s = [1.0d0, 0.0d0, -1.0d0]
            m = [-1.0d0, 1.0d0, -1.0d0]
        case(9)
            s = [-1.0d0, -1.0d0, 0.0d0]
            m = [-1.0d0, 1.0d0, -1.0d0]
        case(10)
            s = [0.0d0, 1.0d0, 1.0d0]
            m = [1.0d0, 1.0d0, -1.0d0]
        case(11)
            s = [1.0d0, -1.0d0, 0.0d0]
            m = [1.0d0, 1.0d0, -1.0d0]
        case(12)
            s = [1.0d0, 0.0d0, 1.0d0]
            m = [1.0d0, 1.0d0, -1.0d0]
        end select
        
        totalRot = matmul(Re, euler(phi_1, phi_2, phi_3))
        s_cur = matmul(totalRot, s)
        m_cur = matmul(totalRot, m)
        
        P = 0.5d0 * (outer_product(s_cur, m_cur) + outer_product(m_cur, s_cur)) / sqrt(6.0d0)
        P = P * mult
        tangent = matmul(euler(phi_1, phi_2,phi_3 ), s) / sqrt(2.0d0)
        normal = matmul(euler(phi_1, phi_2, phi_3), m) * mult / sqrt(3.0d0)
        
    end subroutine palpha
    
    function outer_product(a, b) result(res)
        real(8), intent(in) :: a(3), b(3)
        real(8) :: res(3,3)
        integer :: i, j
        do i = 1, 3
            do j = 1, 3
                res(i,j) = a(i) * b(j)
            end do
        end do
    end function outer_product
end module palpha_module