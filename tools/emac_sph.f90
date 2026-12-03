! Spherical macroscopic energy E_mac(sphere) for each 'Z N' line on stdin.
program emac_sph
    use iso_fortran_env, only: dp => real64
    use nucleus_mod, only: nucleus_property
    use shape_mod, only: epsilon_shape, epsilon_shape_from
    use frldm_mod, only: frldm_variables
    implicit none
    type(nucleus_property) :: nucleus
    type(epsilon_shape) :: shape
    type(frldm_variables) :: frldm
    integer :: Z, N, ios
    do
        read(*, *, iostat=ios) Z, N
        if (ios /= 0) exit
        nucleus%Z = Z; nucleus%N = N
        nucleus%semi1 = nucleus%R0 * (Z + N)**(1.0_dp / 3.0_dp)
        nucleus%epsilon2 = 0; nucleus%gamma_deg = 0; nucleus%epsilon3 = 0
        nucleus%epsilon4 = 0; nucleus%epsilon6 = 0
        call nucleus%calculate_fundamental_properties()
        shape = epsilon_shape_from(nucleus%R_a, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        frldm%verbose = .false.
        call frldm%calculate_frldm_energy(nucleus, shape, frldm%E_frldm)
        print '(2i5, f12.4)', Z, N, frldm%E_frldm
    end do
end program
