! Generate one material-point history in laboratory axes, using the
! unmodified Kolobenko law. Usage: driver <scenario>; CSV goes to stdout.
program driver
    use iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use material_model_module, only: one_step_crytal_plasticity
    implicit none
    real(8), parameter :: dt = 1.0d-3, eta = 5.0d0, p = 2.0d0
    real(8), parameter :: h0 = 534.0d0, tau0 = 60.0d0, taus = 108.0d0, q = 1.4d0
    real(8) :: F(3,3), nFp(3,3), Fp(3,3), PK2(3,3), S(3,3)
    real(8) :: nA, A, ng(24), g(24), angles(3), t, step_dt, shear_rate, tension_rate, detFp
    integer :: step, nsteps, i, j
    character(32) :: scenario

    if (command_argument_count() /= 1) error stop 'usage: driver <scenario>'
    call get_command_argument(1, scenario)
    nsteps = 200
    shear_rate = 1.0d0
    tension_rate = 0.0d0
    select case (trim(scenario))
    case ('shear_identity')
        angles = 0.0d0
    case ('shear_rot_a', 'tension_rot_a')
        angles = [1.01d0, 1.70d0, 2.97d0]
        if (scenario == 'tension_rot_a') then
            nsteps = 100
            shear_rate = 0.0d0
            tension_rate = 1.0d0
        end if
    case ('shear_rot_b', 'mixed_rot_b')
        angles = [0.12d0, 1.95d0, 5.12d0]
        if (scenario == 'mixed_rot_b') tension_rate = 0.5d0
    case default
        error stop 'unknown scenario'
    end select

    nFp = 0.0d0
    do i = 1, 3
        nFp(i,i) = 1.0d0
    end do
    nA = 0.0d0
    ng = tau0
    write(output_unit, '(a)') &
        'step,t,dt,F11,F12,F13,F21,F22,F23,F31,F32,F33,' // &
        'PK211,PK212,PK213,PK221,PK222,PK223,PK231,PK232,PK233,' // &
        'Fp11,Fp12,Fp13,Fp21,Fp22,Fp23,Fp31,Fp32,Fp33,A,' // &
        'g1,g2,g3,g4,g5,g6,g7,g8,g9,g10,g11,g12,g13,g14,g15,g16,g17,g18,g19,g20,g21,g22,g23,g24'
    write(output_unit, '(a,3(a,es0.17e2))') '# kolobenko_angles', (',', angles(i), i=1,3)

    do step = 0, nsteps
        t = real(step, 8) * dt
        step_dt = dt
        if (step == 0) step_dt = 0.0d0
        F = 0.0d0
        F(1,1) = 1.0d0 + tension_rate * t
        F(2,2) = 1.0d0 / sqrt(F(1,1))
        F(3,3) = F(2,2)
        F(1,2) = shear_rate * t
        call one_step_crytal_plasticity(F, nFp, nA, ng, eta, p, h0, taus, tau0, q, step_dt, &
            angles(1), angles(2), angles(3), PK2, Fp, A, g, S)
        if (.not. all(ieee_is_finite(PK2)) .or. .not. all(ieee_is_finite(Fp)) &
            .or. .not. all(ieee_is_finite(g)) .or. .not. ieee_is_finite(A)) error stop 'non-finite history'
        if (A < nA .or. any(g < ng)) error stop 'hardening or accumulated slip decreased'
        write(output_unit, '(i0,*(a,es0.17e2))') step, ',', t, ',', step_dt, &
            ((',', F(i,j), j=1,3), i=1,3), ((',', PK2(i,j), j=1,3), i=1,3), &
            ((',', Fp(i,j), j=1,3), i=1,3), ',', A, (',', g(i), i=1,24)
        nFp = Fp
        nA = A
        ng = g
    end do
    detFp = Fp(1,1)*(Fp(2,2)*Fp(3,3) - Fp(2,3)*Fp(3,2)) &
        - Fp(1,2)*(Fp(2,1)*Fp(3,3) - Fp(2,3)*Fp(3,1)) &
        + Fp(1,3)*(Fp(2,1)*Fp(3,2) - Fp(2,2)*Fp(3,1))
    write(error_unit, '(a,a,es25.17e2)') trim(scenario), ': final det(Fp) = ', detFp
    if (abs(detFp - 1.0d0) > 1.0d-3 .or. A <= 0.0d0) error stop 'invalid final plastic state'
end program driver
