module material_model_module    
    use euler_module
    use palpha_module
    implicit none
contains
    !subroutine material_model(F, nFp, nA, ng, eta, p, h0, taus, tau0, q, dt, phi_1, phi_2, T, Fp, A, g)
    subroutine one_step_crytal_plasticity(F, nFp, nA, ng,  eta, p, h0, taus, tau0, q, dt, phi_1, phi_2, phi_3, PK2,Fp,A, g,S)
        implicit none
        real(8), intent(in) :: F(3,3), nFp(3,3), nA, ng(24), eta, p, h0, taus, tau0, q, dt, phi_1, phi_2, phi_3
        real(8), intent(out) ::  PK2(3,3), Fp(3,3), A, g(24)
        real(8) :: C(6,6), Fe(3,3), Ee(3,3), Eelastic6(6), Se(6), sigRotated(3,3), sig(3,3), S(3,3), Re(3,3)
        real(8) :: tau(24), phi(24), lambda(24), Lp(3,3), h
        integer :: alpha, beta, N
        real(8) :: Rotation(3,3), EeRotated(3,3), Pal(3,3), tangent(3), normal(3), j
        
        ! Elasticity tensor
        C = reshape([ &
            107300.0d0, 60900.0d0, 60900.0d0, 0.0d0, 0.0d0, 0.0d0, &
            60900.0d0, 107300.0d0, 60900.0d0, 0.0d0, 0.0d0, 0.0d0, &
            60900.0d0, 60900.0d0, 107300.0d0, 0.0d0, 0.0d0, 0.0d0, &
            0.0d0, 0.0d0, 0.0d0, 28300.0d0, 0.0d0, 0.0d0, &
            0.0d0, 0.0d0, 0.0d0, 0.0d0, 28300.0d0, 0.0d0, &
            0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 28300.0d0], [6,6])
        
        Rotation = euler(phi_1, phi_2, phi_3) ! тезор поворота в кристаллической системе координат
        N = 24 ! doble slip system
        
        ! Trial elastic deformation gradient
        Fe = matmul(F, inverse_3x3(nFp))
        
        ! Trial elastic Green tensor
        Ee = 0.5d0 * (matmul(transpose(Fe), Fe ) - identity_matrix(3))
        
        ! Rotate Ee to crystal coordinates
        EeRotated = matmul(matmul(transpose(Rotation), Ee), Rotation)
        
        ! Convert to Voigt notation
        Eelastic6 = [EeRotated(1,1), EeRotated(2,2), EeRotated(3,3), &
                    2.0*EeRotated(1,2), 2.0*EeRotated(1,3), 2.0*EeRotated(2,3)]
        
        ! Trial 2nd Piola-Kirchhoff stress
        Se = matmul(C, Eelastic6)
        
        ! Convert back to 3x3 tensor
        sigRotated = reshape([ &
            Se(1), Se(4), Se(5), &
            Se(4), Se(2), Se(6), &
            Se(5), Se(6), Se(3)], [3,3])
        
        ! Rotate stress back to laboratory coordinates
        sig = matmul(matmul(Rotation, sigRotated), transpose(Rotation))
        
        ! Trial Kirchhoff stress
        S = matmul(matmul(Fe, sig), transpose(Fe))
        
        ! Elastic rotation tensor
        Re = matmul(Fe, xsqrtr(inverse_3x3(matmul(transpose(Fe), Fe))))
        
        ! Initialize variables
        A = nA !accumulated strain
        Lp = 0.0d0 !plastic velocity gradient tensor

        ! slip systems
        do alpha = 1, N
            call palpha(alpha, phi_1, phi_2,phi_3, Re, Pal, tangent, normal)
            tau(alpha) = trace(matmul(S, Pal)) !resolved shear stress 
            phi(alpha) = max(0.0d0, tau(alpha) - ng(alpha)) !overstress
            lambda(alpha) = (1.0d0/eta) * (((phi(alpha)/ng(alpha) + 1.0d0)**p - 1.0d0)) !shear strain rate
            Lp = Lp + lambda(alpha) * outer_product(tangent, normal)
            A = A + dt * lambda(alpha)
            !j = (abs(tau(alpha)) - ng(alpha))/ng(alpha)
            !write(20, *)  j 
        end do
        
        ! Update plastic deformation gradient
        Fp = nFp + matmul(Lp, nFp) * dt
        !write(*,*) "det(Fp) = ", det_3x3(Fp)
        ! Update hardening parameters
        g = ng
        h = h0 * (sech(h0 * A / (taus - tau0)))**2
        
        do alpha = 1, N
            do beta = 1, N
                g(alpha) = g(alpha) + dt * h * (q + (1.0 - q) * krondel(alpha, beta)) * lambda(beta)
            end do
        end do
        
        ! Calculate final stress
        Fe = matmul(F, inverse_3x3(Fp))
        Ee = 0.5 * (matmul(transpose(Fe), Fe) - identity_matrix(3))
        EeRotated = matmul(matmul(transpose(Rotation), Ee), Rotation)
        Eelastic6 = [EeRotated(1,1), EeRotated(2,2), EeRotated(3,3), 2.0*EeRotated(1,2), 2.0*EeRotated(1,3), 2.0*EeRotated(2,3)]
        Se = matmul(C, Eelastic6) ! второй тензор Пиолы-Кирхгофа на промежуточной конфигурации
        sigRotated = reshape([ &
        Se(1), Se(4), Se(5), &
        Se(4), Se(2), Se(6), &
        Se(5), Se(6), Se(3)], [3,3])
        sig = matmul(matmul(Rotation, sigRotated), transpose(Rotation))! повёрнутый второй ПК на промежуточной конфигурации 
        
        S = matmul(matmul(Fe, sig), transpose(Fe)) !Тензор Кирхгофа на текущей конфигурации
        !один раз считать инвёрс F
        PK2 = MATMUL(inverse_3x3(F),S)
        PK2 = MATMUL(PK2,TRANSPOSE(inverse_3x3(F))) ! pull-back of S, второй ПК на отсчётной конфигурации
        !T = (1.0 / det_3x3(F)) * S
contains
    function trace(mat) result(tr)
        real(8), intent(in) :: mat(3,3)
        real(8) :: tr
        tr = mat(1,1) + mat(2,2) + mat(3,3)
    end function trace
    
    function sech(x) result(res)
        real(8), intent(in) :: x
        real(8) :: res
        res = 1.0d0 / cosh(x)
    end function sech
    
    function krondel(j, k) result(d)
        integer, intent(in) :: j, k
        integer :: d
        if (j == k .or. abs(j - k) == 12) then
            d = 1
        else
            d = 0
        end if
    end function krondel
    
    function identity_matrix(n) result(mat)
        integer, intent(in) :: n
        real(8) :: mat(n,n)
        integer :: i
        mat = 0.0d0
        do i = 1, n
            mat(i,i) = 1.0d0
        end do
    end function identity_matrix
    
    function inverse_3x3(mat) result(inv)
        real(8), intent(in) :: mat(3,3)
        real(8) :: inv(3,3), det
        det = mat(1,1)*(mat(2,2)*mat(3,3) - mat(2,3)*mat(3,2)) &
            - mat(1,2)*(mat(2,1)*mat(3,3) - mat(2,3)*mat(3,1)) &
            + mat(1,3)*(mat(2,1)*mat(3,2) - mat(2,2)*mat(3,1))
        
        !if (abs(det) < 1e-12) then
        !    inv = 0.0d0
        !    return
        !end if
        
        inv(1,1) = (mat(2,2)*mat(3,3) - mat(2,3)*mat(3,2))
        inv(1,2) = -(mat(1,2)*mat(3,3) - mat(1,3)*mat(3,2))
        inv(1,3) = (mat(1,2)*mat(2,3) - mat(1,3)*mat(2,2))
        
        inv(2,1) = -(mat(2,1)*mat(3,3) - mat(2,3)*mat(3,1))
        inv(2,2) = (mat(1,1)*mat(3,3) - mat(1,3)*mat(3,1))
        inv(2,3) = -(mat(1,1)*mat(2,3) - mat(1,3)*mat(2,1))
        
        inv(3,1) = (mat(2,1)*mat(3,2) - mat(2,2)*mat(3,1))
        inv(3,2) = -(mat(1,1)*mat(3,2) - mat(1,2)*mat(3,1))
        inv(3,3) = (mat(1,1)*mat(2,2) - mat(1,2)*mat(2,1))
        
        inv = inv / det
    end function inverse_3x3
    
    function det_3x3(mat) result(det)
        real(8), intent(in) :: mat(3,3)
        real(8) :: det
        det = mat(1,1)*(mat(2,2)*mat(3,3) - mat(2,3)*mat(3,2)) &
            - mat(1,2)*(mat(2,1)*mat(3,3) - mat(2,3)*mat(3,1)) &
            + mat(1,3)*(mat(2,1)*mat(3,2) - mat(2,2)*mat(3,1))
    end function det_3x3
    
    
    function xsqrtr(a)
      implicit real*8 (a-h,o-z)
      dimension xsqrtr(3,3), a(3,3), xI(3,3), xB(3,3)
      data      xpi/3.141592653589793239d0/

!
!     square root of a symmetric positive definite 3x3 matrix
!     input: a
!     output xsqrttrnsr = a^(1/2)
!  
!    First, find the eigenvalues of a, using Smith's (1961) algorithm

      xp1 = a(1,2)**2.0d0 + a(1,3)**2.0d0 + a(2,3)**2.0d0
      if (xp1.eq.0.0d0) then 
!     a is diagonal.
       xeig1 = a(1,1)
       xeig2 = a(2,2)
       xeig3 = a(3,3)
                       else
      xq = (a(1,1)+a(2,2)+a(3,3))/3.0d0
      xp2=(a(1,1)-xq)**2.0d0 + (a(2,2)-xq)**2.0d0 + (a(3,3)-xq)**2.0d0+2.0d0*xp1
      xp=dsqrt(xp2/6.0d0)
      xI=a
      xI(1,1)=xI(1,1)-xq
      xI(2,2)=xI(2,2)-xq
      xI(3,3)=xI(3,3)-xq
      xB = (1.0d0/xp)*xI      !xI is the 3x3 identity matrix
      
      xr_1 = det_3x3(xB)
      xr = xr_1/2.0d0
!         In exact arithmetic for a symmetric matrix  -1 <= r <= 1
!      but computation error can leave it slightly outside this range.
        if (xr.le.-1.0d0) then
        xphi = xpi/3.0d0
        else if (xr.ge.1.0d0)  then
        xphi = 0.0d0
        else
        xphi = acos(xr)/3.0d0
        endif
!          the eigenvalues satisfy eig3 <= eig2 <= eig1
      xeig1 = xq + 2.0d0*xp*cos(xphi)
      xeig3 = xq + 2.0d0*xp*cos(xphi + (2.0d0*xpi/3.0d0))
      xeig2 = 3.0d0*xq - xeig1 - xeig3 ! since trace(A) = eig1 + eig2 + eig3
                      endif
!       eigenvalues of the square root
      xeig1=xeig1**0.5d0
      xeig2=xeig2**0.5d0
      xeig3=xeig3**0.5d0
!       invariants of the square root
      xI1= xeig1 + xeig2 + xeig3
      xI3= xeig1*xeig2*xeig3
      xI2=0.50d0*(xI1**2.0d0 -xeig1**2.0d0 -xeig2**2.0d0 -xeig3**2.0d0)
      xB = matmul(a,a)    ! now xB stores a^2
      xB = xB + (xI2-xI1**2.0d0)*a   ! now xB stores a^2+[I2-I1^2]a
      xB(1,1) = xB(1,1) - xI1*xI3    
      xB(2,2) = xB(2,2) - xI1*xI3     
      xB(3,3) = xB(3,3) - xI1*xI3    ! now xB stores a^2+[I2-I1^2]a - I1*I3*1
      xsqrtr = (1.0d0/(xI3-xI1*xI2))*xB
    end function xsqrtr

!____________________________________________________________________ 

    end subroutine one_step_crytal_plasticity
end module material_model_module