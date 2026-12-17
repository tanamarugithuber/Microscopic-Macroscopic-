program main
    !---------------------------
    ! FRLDM + Shell + pairing (FRDM2012 macroscopic-microscopic model, finite-range
    ! liquid-drop macroscopic part) for one nucleus.
    !
    !   M_th = E_mac(Z, N, shape) + E_shell + E_pair + E_zp
    !     E_mac           : FRLDM, Eq. (62), as a mass excess (frldm_mod)
    !     E_shell, E_pair : Strutinsky shell correction and Lipkin-Nogami (or BCS) pairing
    !                       correction (shell_bcs_mod)
    !     E_zp            : zero-point energy of the eps2 and gamma vibrations, Sec. 2.11
    !                       (zero_point_mod; only with zpe = .true.)
    !   binding energy B = Z M_H + N M_n - M_th
    !
    ! The shape is the FRDM epsilon parametrisation (eps2, gamma, eps3, eps4, eps6), Eqs. (17)-(25);
    ! eps1 follows from eps3 by the centre-of-mass condition (shape_mod).
    ! With search = .true. the potential energy E_mac + E_shell + E_pair is minimised and the
    ! final result is given at the minimum. search_method = 'pattern' (default) minimises in
    ! (eps2, eps3, eps4, eps6) on a lattice of step d_eps by a pattern search from several
    ! starting points, as FRDM2012 (Sec. 3, step 3); 'grid' scans the (eps2, eps4) grid.
    ! With gamma_corr = .true. the effect of axial asymmetry is added as in FRDM2012 (Sec. 3,
    ! steps 2 and 4): E_pot is minimised in (eps2, eps4, gamma) with eps3 = eps6 = 0 by a pattern
    ! search (step d_eps, d_gamma_deg for gamma, 0 <= eps2, 0 <= gamma <= 60 deg). If the lowest
    ! axially asymmetric minimum (0 < gamma < 60 deg) is below E_pot of the axially symmetric
    ! ground state (eps2, eps3, eps4, eps6), the difference dE_gamma < 0 is added to E_s+p and M_th.
    ! The listed shape stays the axially symmetric one, as in the FRDM2012 table.
    ! With zpe = .true. (default) the zero-point energy is added at the final shape: E_pot is
    ! computed at eps2 +- 0.05, 0.10, 0.15 (and gamma +- 5, 10, 15 deg when eps2 >= 0.17) and the
    ! stiffness C is fitted by a least-squares parabola. For eps2 < 0.17, E_0,gamma = E_0,eps2.
    !
    ! Input: namelist &frldm_input in the file given as the first argument (default
    ! input.nml); without the file the defaults below (208Pb, spherical) are used.
    !   Z, N                 : proton and neutron numbers
    !   eps2, gamma_deg, eps3, eps4, eps6 : deformation (gamma in degree)
    !   pairing              : 'LN' (default) or 'BCS'
    !   n_gh                 : Gauss-Hermite points per axis of the single-particle problem
    !   use_grid, h, n_times : B_1, B_3 from the grid + Hockney method instead of the surface
    !                          integrals (cross-check; grid spacing h fm, box n_times x nucleus)
    !   search               : ground-state search
    !   search_method        : 'pattern' (default) or 'grid'
    !   eps2_min, eps2_max, eps3_max, eps4_min, eps4_max, eps6_min, eps6_max : search range
    !                          (eps3 from 0 to eps3_max, since E(-eps3) = E(eps3); min = max fixes
    !                          the variable)
    !   d_eps, d_eps_start   : final and first step of the pattern search
    !   d_eps2, d_eps4       : steps of the 'grid' search
    !   n_gh_search          : Gauss-Hermite points during the search (0: same as n_gh)
    !   gamma_corr           : axial-asymmetry correction dE_gamma (default .false.; it costs a
    !                          pattern search in (eps2, eps4, gamma), typically 100-300 shapes)
    !   d_gamma_deg          : final gamma step of that search in degree (default 2.5, as FRDM2012;
    !                          the first step is d_gamma_deg * d_eps_start / d_eps)
    !   zpe                  : add the zero-point energy (6 or 12 more shapes)
    !   wigner_odd_nz        : add the Wigner term W/A for odd-odd N = Z nuclei as in Eq. (62)
    !                          (default .true.; the FRDM2012 table M_th^FL agrees with .false.)
    !   pair_nmin            : minimum number of levels above and below the Fermi level in the
    !                          pairing window (default 1 = Moller-Nix rule only; 3 reproduces the
    !                          FRDM2012 E_s+p of 56Ni and 100Sn)
    !---------------------------
    ! 【日本語での説明】
    ! 1 つの原子核について FRLDM + 殻補正 + 対補正の質量を計算する.
    !   M_th = E_mac(Z, N, 形状) + E_shell + E_pair + E_zp   (質量超過 [MeV])
    !   B    = Z M_H + N M_n - M_th                    (結合エネルギー [MeV])
    !   E_mac : frldm_mod (FRDM2012 式 62),  E_shell, E_pair : shell_bcs_mod
    ! 入力は namelist &frldm_input (第 1 引数のファイル, 既定 input.nml).
    ! search = .true. なら E_mac + E_shell + E_pair が最小の形状を探し, その形状で詳しい結果を出力する.
    !   search_method = 'pattern' (既定): (eps2, eps3, eps4, eps6) の刻み d_eps の格子上で,
    !     いくつかの初期点からパターン探索 (FRDM2012 3 章の手順 3 と同じ離散最小化) をする.
    !   search_method = 'grid': これまでどおり (eps2, eps4) の格子を全部計算する.
    ! zpe = .true. (既定) なら, 最後の形状で零点エネルギー E_zp (2.11 節, zero_point_mod) を足す.
    !   eps2 +- 0.05, 0.10, 0.15 (eps2 >= 0.17 なら gamma +- 5, 10, 15 度も) で E_pot を計算し,
    !   7 点の最小二乗放物線からかたさ C を求める. eps2 < 0.17 では E_0,gamma = E_0,eps2.
    !$ use omp_lib
    use iso_fortran_env, only: real64
    use constant_mod, only: pi
    use nucleus_mod, only: nucleus_property
    use grid_mod, only: grid_type
    use shape_mod, only: epsilon_shape, epsilon_shape_from
    use frldm_mod, only: frldm_variables, M_H, M_n
    use micro_constant_mod, only: microscopic_variables
    use shell_bcs_mod, only: shell_bcs_result, shell_bcs_calculation, nucleon_correction, pair_window_min
    use zero_point_mod, only: B_eps2_irr, B_gamma_irr, stiffness_fit, zero_point_energy

    implicit none
    integer, parameter :: dp = real64

    ! 入力変数 (namelist &frldm_input) と既定値 (208Pb, 球形):
    !   Z, N        : 陽子数, 中性子数
    !   eps2, gamma_deg, eps3, eps4, eps6 : 変形 (gamma は度). eps1 は eps3 から重心条件で決まる
    !   pairing     : 'LN' (Lipkin-Nogami, 既定) または 'BCS'
    !   n_gh        : 一粒子問題の Gauss-Hermite 点数 (1 軸あたり)
    !   use_grid, h, n_times : B_1, B_3 を格子 + Hockney 法で求める (検算用;
    !                          格子間隔 h [fm], 箱は核の n_times 倍)
    !   search      : 基底状態探索をするか
    !   search_method : 'pattern' (既定) または 'grid'
    !   eps2_min, eps2_max, eps3_max, eps4_min, eps4_max, eps6_min, eps6_max : 探索範囲
    !                 (E(-eps3) = E(eps3) なので eps3 は 0 から eps3_max. min = max ならその変数は固定)
    !   d_eps, d_eps_start : パターン探索の最後と最初の刻み
    !   d_eps2, d_eps4     : 'grid' の刻み
    !   n_gh_search : 探索中の Gauss-Hermite 点数 (0 なら n_gh と同じ)
    !   gamma_corr  : 軸非対称の補正 dE_gamma を足すか (既定 .false.). FRDM2012 3 章の手順 2, 4 と同じく,
    !                 eps3 = eps6 = 0 として (eps2, eps4, gamma) でパターン探索し, 軸非対称な極小
    !                 (0 < gamma < 60 度) が軸対称の基底状態 (eps2, eps3, eps4, eps6) より低ければ,
    !                 その差 dE_gamma (< 0) を E_s+p と M_th に足す. 出力する形は軸対称のまま (表と同じ).
    !   d_gamma_deg : そのときの gamma の最後の刻み [度] (既定 2.5, FRDM2012 と同じ)
    !   zpe         : 零点エネルギーを足すか (形状を 6 点または 12 点余分に計算する)
    !   wigner_odd_nz : Z と N が奇数で等しい核に Wigner 項 W/A を足すか (式 62, 既定 .true.).
    !                 FRDM2012 の表の M_th^FL は .false. の値に合う (差はちょうど W/A).
    !   pair_nmin   : 対相関の窓でフェルミ面の上下に最低限とる準位数 (既定 1 = 従来の決め方).
    !                 3 にすると 56Ni, 100Sn の E_s+p が FRDM2012 の表に合う.
    integer :: Z = 82, N = 126, n_gh = 44, n_times = 3, n_gh_search = 0, pair_nmin = 1
    real(dp) :: eps2 = 0.0_dp, gamma_deg = 0.0_dp, eps4 = 0.0_dp, eps6 = 0.0_dp, h = 0.5_dp
    real(dp) :: eps1 = 0.0_dp, eps3 = 0.0_dp
    character(8) :: pairing = 'LN'
    logical :: use_grid = .false., search = .false., zpe = .true.
    logical :: make_table = .false., gamma_corr = .false.
    logical :: wigner_odd_nz = .true.
    ! data_table の作成 
    integer :: t1, t2, t_rate, t_max, diff
    character(8) :: search_method = 'pattern'
    real(dp) :: eps2_min = -0.30_dp, eps2_max = 0.45_dp, d_eps2 = 0.05_dp
    real(dp) :: eps4_min = -0.12_dp, eps4_max = 0.12_dp, d_eps4 = 0.04_dp
    real(dp) :: eps3_max = 0.20_dp, eps6_min = -0.08_dp, eps6_max = 0.08_dp
    real(dp) :: d_eps = 0.01_dp, d_eps_start = 0.04_dp, d_gamma_deg = 2.5_dp
    ! gamma_tri, e_tri: lowest axially asymmetric minimum of gamma_search (eps2_tri, eps4_tri, gamma_tri)
    real(dp) :: dE_gamma = 0.0_dp, eps2_tri = 0.0_dp, eps4_tri = 0.0_dp, gamma_tri = 0.0_dp
    namelist /frldm_input/ Z, N, eps2, gamma_deg, eps3, eps4, eps6, pairing, n_gh, use_grid, h, n_times, &
                           search, search_method, eps2_min, eps2_max, d_eps2, eps4_min, eps4_max, d_eps4, &
                           eps3_max, eps6_min, eps6_max, d_eps, d_eps_start, n_gh_search, zpe, make_table, &
                           gamma_corr, d_gamma_deg, wigner_odd_nz, pair_nmin

    character(256) :: file_name
    logical :: exists
    integer :: unit, ios, n_gh_final
    ! cache of pattern_search and gamma_search: lattice points c_x(:, i) with E_pot c_e(i), n_eval shapes computed
    integer, allocatable :: c_x(:,:)
    real(dp), allocatable :: c_e(:)
    integer :: n_eval = 0
    integer, parameter :: gamma_fixed = -100000   ! lattice index meaning "gamma = gamma_deg"
    real(dp) :: e_pot
    type(frldm_variables) :: frldm
    type(microscopic_variables) :: mv
    type(shell_bcs_result) :: res

    character(256) :: Z_num, N_num
    real(dp) :: E_bind, B_A, E_zp, M_th, e_mac_out, e_sp_out

    call system_clock(t1)

    file_name = 'input.nml'
    if (command_argument_count() >= 1) call get_command_argument(1, file_name)
    inquire(file=trim(file_name), exist=exists)
    if (exists) then
        open(newunit=unit, file=trim(file_name), status='old', action='read')
        read(unit, nml=frldm_input, iostat=ios)
        close(unit)
        if (ios /= 0) stop "main: error reading namelist &frldm_input"
        print '(a, a)', " input: ", trim(file_name)
    else
        print '(a, a, a)', " input: ", trim(file_name), " not found, defaults used"
    end if

    frldm%wigner_odd_nz = wigner_odd_nz
    if (.not. wigner_odd_nz) print '(a)', " wigner_odd_nz = .false.: no W/A term for odd-odd N = Z"
    pair_window_min = max(1, pair_nmin)
    if (pair_window_min > 1) print '(a, i0, a)', " pair_nmin = ", pair_window_min, &
        ": at least this many levels above and below the Fermi level in the pairing window"

    if (search) then
        n_gh_final = n_gh
        if (n_gh_search > 0) n_gh = n_gh_search
        if (search_method == 'grid') then
            call grid_search()
        else if (search_method == 'pattern') then
            call pattern_search()
        else
            stop "main: search_method must be 'pattern' or 'grid'"
        end if
        n_gh = n_gh_final
    end if

    if (gamma_corr) then
        n_gh_final = n_gh
        if (n_gh_search > 0) n_gh = n_gh_search
        call gamma_search()
        n_gh = n_gh_final
    end if

    call calculate(eps2, gamma_deg, eps3, eps4, eps6, .true., e_pot)
    ! E_mac, E_s+p of the final shape: add_zero_point overwrites frldm and res
    e_mac_out = frldm%E_frldm
    e_sp_out = res%e_micro + dE_gamma
    if (zpe) then
        call add_zero_point(e_pot, E_zp, M_th, E_bind, B_A)
    else
        E_zp = 0.0_dp
        M_th = e_pot + dE_gamma
        E_bind = M_H * Z + M_n * N - M_th
        B_A = E_bind / (Z + N)
        if (gamma_corr) then
            print '(a)', " --- result with the axial-asymmetry correction [MeV]"
            print '(a, f12.4)', "   dE_gamma              : ", dE_gamma
            print '(a, f12.4)', "   E_s+p (ground state)  : ", e_sp_out
            print '(a, f12.4)', "   mass excess M_th      : ", M_th
            print '(a, f12.4)', "   binding energy B      : ", E_bind
        end if
    end if

    ! Output the data to a file
    write(*,*) "Writing results to text file..."
    write(Z_num, '(I3.3)') Z
    write(N_num, '(I3.3)') N
    ! the files go to data/ under the current directory; if it does not exist, nothing is written
    open(newunit=unit, file="data/results"//trim(Z_num)//"_"//trim(N_num)//".txt", status="replace", &
         action="write", iostat=ios)
    if (ios /= 0) then
        write(*,*) "warning: cannot open data/results"//trim(Z_num)//"_"//trim(N_num)//".txt (no data directory?)"
    else
        write(unit,*) "Z = ", Z
        write(unit,*) " N = ", N
        write(unit,*) " eps2 = ", eps2
        write(unit,*) " eps3 = ", eps3
        write(unit,*) " eps4 = ", eps4
        write(unit,*) " eps6 = ", eps6
        write(unit,*) " E_mac = ", e_mac_out
        write(unit,*) " E_shell + E_pair = ", e_sp_out
        if (gamma_corr) then
            write(unit,*) " dE_gamma = ", dE_gamma
            write(unit,*) " triaxial minimum eps2, eps4, gamma_deg = ", eps2_tri, eps4_tri, gamma_tri
        end if
        write(unit,*) " E_zp = ", E_zp
        write(unit,*) " M_th = ", M_th
        write(unit,*) " B = ", E_bind
        write(unit,*) " B / A = ", B_A
        close(unit)
        write(*,*) "Results written to data/results"//trim(Z_num)//"_"//trim(N_num)//".txt"
    end if
    if (make_table) then
        open(newunit=unit, file="data/data_table.txt", status="unknown", position="append", action="write", &
             iostat=ios)
        if (ios /= 0) then
            write(*,*) "warning: cannot open data/data_table.txt (no data directory?)"
        else
            ! with gamma_corr, dE_gamma (included in E_s+p and M_th) is appended as the last column
            if (gamma_corr) then
                write(unit,*) Z, N, eps2, eps3, eps4, eps6, e_mac_out, e_sp_out, E_zp, M_th, E_bind, B_A, dE_gamma
            else
                write(unit,*) Z, N, eps2, eps3, eps4, eps6, e_mac_out, e_sp_out, E_zp, M_th, E_bind, B_A
            end if
            close(unit)
            write(*,*) "Results appended to data/data_table.txt"
        end if
    end if

    write(*,*) "Finished to calculate the mass of the nucleus."

    call system_clock(t2, t_rate, t_max)
    if (t1 > t2) then
        diff = t_max - t1 + t2 + 1
        print '(a, f8.2, a)', " total time: ", real(diff, dp) / real(t_rate, dp), " s"
    else
        diff = t2 - t1
        print '(a, f8.2, a)', " total time: ", real(diff, dp) / real(t_rate, dp), " s"
    end if

contains

    subroutine grid_search()
        ! E_pot on the full (eps2, eps4) grid, eps3 and eps6 fixed at the input values
        ! 【日本語】(eps2, eps4) の格子を全部計算し, 最小の点を eps2, eps4 に入れる.
        integer :: i2, i4, n2, n4
        real(dp) :: e_best, best(2)

        n2 = nint((eps2_max - eps2_min) / d_eps2)
        n4 = nint((eps4_max - eps4_min) / d_eps4)
        print '(a)', " ground-state search: E_pot = E_mac + E_shell + E_pair [MeV]"
        print '(a)', "     eps2     eps4        E_mac     E_s+p      E_pot"
        e_best = huge(1.0_dp)
        do i2 = 0, n2
            do i4 = 0, n4
                call calculate(eps2_min + i2 * d_eps2, gamma_deg, eps3, eps4_min + i4 * d_eps4, eps6, .false., e_pot)
                print '(2f9.3, 3f11.4)', eps2_min + i2 * d_eps2, eps4_min + i4 * d_eps4, frldm%E_frldm, &
                      res%e_micro, e_pot
                if (e_pot < e_best) then
                    e_best = e_pot
                    best = [eps2_min + i2 * d_eps2, eps4_min + i4 * d_eps4]
                end if
            end do
        end do
        print '(a, 2f8.3)', " minimum on the grid at eps2, eps4 = ", best
        eps2 = best(1)
        eps4 = best(2)
    end subroutine grid_search

    subroutine pattern_search()
        ! Discrete minimisation of E_pot in (eps2, eps3, eps4, eps6) on the lattice eps = d_eps * i,
        ! as FRDM2012 (Sec. 3, step 3). From each starting point: compute the 8 neighbours
        ! x +- s e_k, move to the lowest one if it is below x, otherwise halve s (from
        ! d_eps_start / d_eps down to 1). Computed points are cached, so overlapping paths are
        ! free. Starting points: the input shape, (eps2, eps4) = (+-0.25, +-0.04) and spherical,
        ! each with eps3 = 0 and 0.10 (eps6 = 0). eps3 >= 0 only, since E(-eps3) = E(eps3).
        ! gamma is fixed at gamma_deg. The lowest local minimum is put in eps2, eps3, eps4, eps6.
        ! 【日本語】
        ! 【目的】(eps2, eps3, eps4, eps6) の刻み d_eps の格子上で E_pot の極小を探し,
        ! いちばん低いものを基底状態の形として eps2, eps3, eps4, eps6 に入れる.
        ! 【手順】1. 初期点: 入力の形, (eps2, eps4) = (+-0.25, +-0.04) と球形. それぞれ eps3 = 0 と 0.10.
        !         2. 今の点 x から各軸 +-s の 8 近傍を計算し, x より低い最小の近傍へ移る (descend).
        !            低い近傍がなければ s を半分にし (d_eps_start -> ... -> d_eps), s = d_eps で
        !            下がらなければそこが極小.
        !         3. 計算した点は覚えておき (キャッシュ), 同じ点は計算し直さない.
        ! eps3 は E(-eps3) = E(eps3) なので 0 以上だけを調べる. gamma は gamma_deg に固定.
        integer, parameter :: max_start = 11
        integer :: lo(5), hi(5), x(5), x_glob(5), x_start(5, max_start)
        integer :: is, n_start, i_s2, i_s4, i_s3, ig
        real(dp) :: e_x, e_glob, starts(4, max_start)

        ig = gamma_index(gamma_deg)
        lo = [nint(eps2_min / d_eps), 0, nint(eps4_min / d_eps), nint(eps6_min / d_eps), ig]
        hi = [nint(eps2_max / d_eps), nint(eps3_max / d_eps), nint(eps4_max / d_eps), nint(eps6_max / d_eps), ig]
        if (any(hi < lo)) stop "main: pattern_search needs min <= max for every eps"

        ! starting points (rounded to the lattice and clipped to the range; duplicates removed)
        n_start = 1
        starts(:, 1) = [eps2, abs(eps3), eps4, eps6]
        do i_s3 = 0, 1
            do i_s2 = -1, 1, 2
                do i_s4 = -1, 1, 2
                    n_start = n_start + 1
                    starts(:, n_start) = [0.25_dp * i_s2, 0.10_dp * i_s3, 0.04_dp * i_s4, 0.0_dp]
                end do
            end do
            n_start = n_start + 1
            starts(:, n_start) = [0.0_dp, 0.10_dp * i_s3, 0.0_dp, 0.0_dp]
        end do
        do is = 1, n_start
            x_start(:, is) = [nint(starts(:, is) / d_eps), ig]
        end do
        call unique_starts(x_start, n_start, lo, hi)

        print '(a)', " ground-state search (pattern search): E_pot = E_mac + E_shell + E_pair [MeV]"
        print '(a, f6.3, a, f6.3, a, i3)', " step ", step0() * d_eps, " -> ", d_eps, ",  starting points: ", n_start
        print '(a)', "     eps2     eps3     eps4     eps6   gamma        E_mac     E_s+p      E_pot"
        e_glob = huge(1.0_dp)
        x_glob = x_start(:, 1)
        do is = 1, n_start
            x = x_start(:, is)
            print '(a, i3, a, 4f9.3)', " -- start ", is, " at ", x(1:4) * d_eps
            call descend(x, lo, hi, e_x)
            print '(a, 4f9.3, a, f11.4)', " local minimum at", x(1:4) * d_eps, "   E_pot ", e_x
            if (e_x < e_glob) then
                e_glob = e_x
                x_glob = x
            end if
        end do
        print '(a, i6)', " shapes computed: ", n_eval
        print '(a, 4f8.3, a, f11.4)', " lowest minimum at eps2, eps3, eps4, eps6 = ", x_glob(1:4) * d_eps, &
              "   E_pot ", e_glob
        eps2 = x_glob(1) * d_eps
        eps3 = x_glob(2) * d_eps
        eps4 = x_glob(3) * d_eps
        eps6 = x_glob(4) * d_eps
    end subroutine pattern_search

    subroutine gamma_search()
        ! Axial-asymmetry correction of FRDM2012 (Sec. 3, steps 2 and 4).
        ! E_pot is minimised in (eps2, eps4, gamma) with eps3 = eps6 = 0 on the lattice
        ! eps = d_eps * i, gamma = d_gamma_deg * i, 0 <= eps2 <= eps2_max, eps4_min <= eps4 <= eps4_max,
        ! 0 <= gamma <= 60 deg (an oblate shape eps2 < 0, gamma = 0 is eps2 > 0, gamma = 60 deg;
        ! the gamma dependence of the eps4 term, Eq. 23, keeps this equivalence), by the pattern
        ! search of pattern_search. Starting points: the axially symmetric ground state mapped
        ! to (|eps2|, eps4, 0 or 60 deg), (eps2, eps4) = (0.25, +-0.04) at gamma = 0, 30, 60 deg and
        ! (0.10, 0) at 30 deg. The lowest minimum with 0 < gamma < 60 deg (and eps2 > 0) is the
        ! axially asymmetric minimum; if it lies below E_pot of the axially symmetric ground state
        ! (eps2, eps3, eps4, eps6, gamma_deg), dE_gamma = E_tri - E_gs (< 0), otherwise 0.
        ! FRDM2012 used a full (eps2, eps4, gamma) grid with steps 0.025, 0.02 and 2.5 deg.
        ! 【日本語】
        ! 【目的】FRDM2012 3 章の手順 2, 4 の軸非対称補正 dE_gamma を求める.
        ! 【手順】1. eps3 = eps6 = 0 として (eps2, eps4, gamma) の格子 (eps は刻み d_eps, gamma は d_gamma_deg 度,
        !            0 <= eps2, 0 <= gamma <= 60 度) でパターン探索する. eps2 < 0 の扁平形は
        !            eps2 > 0, gamma = 60 度と同じ形なので eps2 >= 0 だけでよい.
        !         2. 初期点: 軸対称の基底状態を (|eps2|, eps4, 0 または 60 度) に移したもの,
        !            (eps2, eps4) = (0.25, +-0.04) の gamma = 0, 30, 60 度, (0.10, 0) の 30 度.
        !         3. 0 < gamma < 60 度の極小のうち最低のもの E_tri が, 軸対称の基底状態の E_gs より
        !            低ければ dE_gamma = E_tri - E_gs, そうでなければ 0.
        integer, parameter :: max_start = 8
        integer :: lo(5), hi(5), x(5), x_start(5, max_start), x_tri(5)
        integer :: is, n_start, i_s4, i60, i_gs(5)
        real(dp) :: e_x, e_gs, e_tri
        real(dp), parameter :: gs_g(3) = [0.0_dp, 30.0_dp, 60.0_dp]
        integer :: ig

        if (d_gamma_deg <= 0.0_dp) stop "main: gamma_search needs d_gamma_deg > 0"
        i60 = nint(60.0_dp / d_gamma_deg)
        lo = [0, 0, nint(eps4_min / d_eps), 0, 0]
        hi = [nint(max(eps2_max, abs(eps2_min)) / d_eps), 0, nint(eps4_max / d_eps), 0, i60]
        if (any(hi < lo)) stop "main: gamma_search needs eps4_min <= eps4_max"

        ! E_pot of the axially symmetric ground state (same n_gh as the search)
        i_gs = [nint(eps2 / d_eps), nint(eps3 / d_eps), nint(eps4 / d_eps), nint(eps6 / d_eps), gamma_index(gamma_deg)]
        if (all(abs([eps2, eps3, eps4, eps6] - i_gs(1:4) * d_eps) < 1.0e-9_dp)) then
            call energy_at(i_gs, e_gs)
        else
            call calculate(eps2, gamma_deg, eps3, eps4, eps6, .false., e_gs)
        end if

        n_start = 1
        x_start(:, 1) = [abs(nint(eps2 / d_eps)), 0, nint(eps4 / d_eps), 0, merge(i60, 0, eps2 < 0.0_dp)]
        do ig = 1, 3
            do i_s4 = -1, 1, 2
                n_start = n_start + 1
                x_start(:, n_start) = [nint(0.25_dp / d_eps), 0, nint(0.04_dp * i_s4 / d_eps), 0, &
                                       nint(gs_g(ig) / d_gamma_deg)]
            end do
        end do
        n_start = n_start + 1
        x_start(:, n_start) = [nint(0.10_dp / d_eps), 0, 0, 0, nint(30.0_dp / d_gamma_deg)]
        call unique_starts(x_start, n_start, lo, hi)

        print '(a)', " axial-asymmetry search in (eps2, eps4, gamma), eps3 = eps6 = 0 (FRDM2012 Sec. 3, steps 2, 4)"
        print '(a, f6.3, a, f6.3, a, f5.1, a, f5.1, a, i3)', " step ", step0() * d_eps, " -> ", d_eps, &
              ",  gamma step [deg] ", step0() * d_gamma_deg, " -> ", d_gamma_deg, ",  starting points: ", n_start
        print '(a)', "     eps2     eps3     eps4     eps6   gamma        E_mac     E_s+p      E_pot"
        e_tri = huge(1.0_dp)
        x_tri = -1
        do is = 1, n_start
            x = x_start(:, is)
            print '(a, i3, a, 2f9.3, f9.2)', " -- start ", is, " at eps2, eps4, gamma ", x(1) * d_eps, x(3) * d_eps, &
                  x(5) * d_gamma_deg
            call descend(x, lo, hi, e_x)
            print '(a, 2f9.3, f9.2, a, f11.4)', " local minimum at eps2, eps4, gamma ", x(1) * d_eps, x(3) * d_eps, &
                  x(5) * d_gamma_deg, "   E_pot ", e_x
            if (x(5) > 0 .and. x(5) < i60 .and. x(1) > 0 .and. e_x < e_tri) then
                e_tri = e_x
                x_tri = x
            end if
        end do
        print '(a, i6)', " shapes computed (all searches): ", n_eval
        print '(a, 5f8.3, a, f11.4)', " axially symmetric ground state eps2, eps3, eps4, eps6, gamma = ", &
              eps2, eps3, eps4, eps6, gamma_deg, "   E_pot ", e_gs
        if (x_tri(1) < 0) then
            print '(a)', " no axially asymmetric minimum (0 < gamma < 60 deg) found: dE_gamma = 0"
            dE_gamma = 0.0_dp
        else
            eps2_tri = x_tri(1) * d_eps
            eps4_tri = x_tri(3) * d_eps
            gamma_tri = x_tri(5) * d_gamma_deg
            dE_gamma = min(0.0_dp, e_tri - e_gs)
            print '(a, 2f8.3, f8.2, a, f11.4)', " lowest axially asymmetric minimum eps2, eps4, gamma = ", &
                  eps2_tri, eps4_tri, gamma_tri, "   E_pot ", e_tri
            if (e_tri >= e_gs) print '(a)', " it is above the axially symmetric ground state: dE_gamma = 0"
        end if
        print '(a, f11.4)', " dE_gamma [MeV] = ", dE_gamma
    end subroutine gamma_search

    ! 【目的】格子点 x から各軸 +-s の近傍へ下り続け, 極小 x と E_pot e_x を返す. lo = hi の軸は動かさない.
    subroutine descend(x, lo, hi, e_x)
        ! pattern search from x: move to the lowest of the neighbours x +- s e_k while it is lower,
        ! otherwise halve s; ends at a lattice local minimum (s = 1). Axes with lo = hi are fixed.
        integer, intent(inout) :: x(5)
        integer, intent(in) :: lo(5), hi(5)
        real(dp), intent(out) :: e_x
        integer :: s, k, sgn, y(5), xb(5)
        real(dp) :: e_y, e_b

        x = min(max(x, lo), hi)
        call energy_at(x, e_x)
        s = step0()
        do
            xb = x
            e_b = e_x
            do k = 1, 5
                if (lo(k) == hi(k)) cycle
                do sgn = -1, 1, 2
                    y = x
                    y(k) = x(k) + sgn * s
                    if (y(k) < lo(k) .or. y(k) > hi(k)) cycle
                    call energy_at(y, e_y)
                    if (e_y < e_b) then
                        e_b = e_y
                        xb = y
                    end if
                end do
            end do
            if (any(xb /= x)) then
                x = xb
                e_x = e_b
            else if (s > 1) then
                s = max(1, s / 2)
            else
                exit
            end if
        end do
    end subroutine descend

    ! 【目的】初期点を範囲 [lo, hi] に収め, 重複を除く (n_start を詰め直す).
    subroutine unique_starts(x_start, n_start, lo, hi)
        integer, intent(inout) :: x_start(:, :), n_start
        integer, intent(in) :: lo(5), hi(5)
        integer :: is, js, k
        logical :: dup
        js = 0
        do is = 1, n_start
            x_start(:, is) = min(max(x_start(:, is), lo), hi)
            dup = .false.
            do k = 1, js
                if (all(x_start(:, k) == x_start(:, is))) dup = .true.
            end do
            if (dup) cycle
            js = js + 1
            x_start(:, js) = x_start(:, is)
        end do
        n_start = js
    end subroutine unique_starts

    ! 最初の刻み (格子の歩数)
    integer function step0()
        step0 = max(1, nint(d_eps_start / d_eps))
    end function step0

    ! 【目的】gamma [度] の格子番号. d_gamma_deg の整数倍でなければ gamma_fixed (gamma_deg そのものを使う印).
    integer function gamma_index(g)
        real(dp), intent(in) :: g
        gamma_index = nint(g / d_gamma_deg)
        if (abs(gamma_index * d_gamma_deg - g) > 1.0e-9_dp) gamma_index = gamma_fixed
    end function gamma_index

    ! 【目的】格子点 xi の E_pot を返す. 計算済みならキャッシュの値を使い, なければ計算して覚える.
    subroutine energy_at(xi, e)
        ! E_pot at the lattice point xi: eps2, eps3, eps4, eps6 = d_eps * xi(1:4), gamma = d_gamma_deg * xi(5)
        ! (gamma_deg if xi(5) = gamma_fixed), from the cache if computed
        integer, intent(in) :: xi(5)
        real(dp), intent(out) :: e
        real(dp) :: g
        integer :: i
        if (.not. allocated(c_e)) allocate(c_x(5, 0), c_e(0))
        do i = 1, size(c_e)
            if (all(c_x(:, i) == xi)) then
                e = c_e(i)
                return
            end if
        end do
        g = merge(gamma_deg, xi(5) * d_gamma_deg, xi(5) == gamma_fixed)
        call calculate(xi(1) * d_eps, g, xi(2) * d_eps, xi(3) * d_eps, xi(4) * d_eps, .false., e)
        n_eval = n_eval + 1
        print '(4f9.3, f8.2, 3f11.4)', xi(1:4) * d_eps, g, frldm%E_frldm, res%e_micro, e
        c_x = reshape([c_x, xi], [5, size(c_e) + 1])
        c_e = [c_e, e]
    end subroutine energy_at

    subroutine add_zero_point(e_gs, E_zp, M_th, E_bind, B_A)
        ! E_zp = E_0,eps2 + E_0,gamma at the shape (eps2, gamma_deg, eps3, eps4, eps6), FRDM2012 Sec. 2.11.
        ! E_pot at lambda_gs + k h (k = -3..3, h = 0.05 for eps2, 5 deg for gamma), other
        ! deformations fixed; C from the least-squares parabola (zero_point_mod).
        ! |eps2| < 0.17: E_0,gamma = E_0,eps2 (the gamma curvature is not computed). FRDM2012 writes
        ! "eps2 < 0.17"; the reason given (near the sphere Delta E_gamma is hard to compute) means
        ! |eps2|, and the signed reading skips gamma for every oblate nucleus (+0.39 MeV mean
        ! deviation of E_mac + E_zp from the table for eps2 <= -0.17, +0.30 with |eps2|).
        ! With gamma_corr and an axially asymmetric minimum below the axial ground state
        ! (dE_gamma < 0), the scans are centred at that minimum (eps2_tri, gamma_tri, eps4_tri,
        ! eps3 = eps6 = 0), as FRDM2012 does for its triaxial ground states, and the inertias
        ! are interpolated linearly in gamma between the prolate (gamma = 0) and oblate
        ! (gamma = 60 deg, = -eps2 at gamma = 0) axis values (FRDM2012 gives no formula).
        ! The shape is not a minimum when the fitted stiffness C <= 0 (light, soft nuclei):
        ! then E_0,eps2 = 0, or E_0,gamma = E_0,eps2 as for eps2 < 0.17, with a warning.
        ! E_mac and E_s+p of the ground state are taken from the last call of calculate
        ! (the one that gave e_gs) before the scan overwrites them.
        ! 【日本語】
        ! 【目的】最後の形状で零点エネルギー E_zp を求め, M_th + E_zp を表示する.
        ! 【手順】1. eps2 を +-0.05, +-0.10, +-0.15 ずらした 6 点で E_pot を計算 (他の変形は固定).
        !         2. 基底状態の e_gs と合わせた 7 点から zero_eps2 で E_0,eps2.
        !         3. eps2 >= 0.17 なら gamma を +-5, +-10, +-15 度ずらして同様に E_0,gamma.
        !            |eps2| < 0.17 なら E_0,gamma = E_0,eps2 (FRDM2012 2.11 節. 論文の字面は eps2 < 0.17 だが,
        !            理由 (球に近いと求めにくい) から絶対値と読む).
        !         gamma_corr で軸非対称の極小のほうが低ければ (dE_gamma < 0), その極小のまわりでずらす.
        !         慣性は gamma について長楕円軸 (gamma = 0) と扁平軸 (60 度) の値を線形に補間する.
        ! かたさ C <= 0 (その方向で極小になっていない. 軽くやわらかい核で起こる) のときは止めずに
        ! 警告を出し, eps2 方向は E_0,eps2 = 0, gamma 方向は E_0,gamma = E_0,eps2 とする.
        ! 基底状態の E_mac, E_s+p は, ずらした形の計算で上書きされる前に控えておく.
        real(dp), intent(in) :: e_gs
        real(dp), parameter :: h_eps = 0.05_dp, h_gam_deg = 5.0_dp, eps2_gamma_min = 0.17_dp
        type(nucleus_property) :: nuc
        real(dp) :: E7(7), e0_eps2, e0_gamma, e_mac_gs, e_sp_gs
        real(dp) :: c2, cg, c3, c4, c6, ec, w, B_e2, B_g
        real(dp), intent(out) :: E_bind, B_A, M_th, E_zp
        integer :: k

        e_mac_gs = frldm%E_frldm
        e_sp_gs = res%e_micro

        nuc%Z = Z
        nuc%N = N
        nuc%semi1 = nuc%R0 * (Z + N)**(1.0_dp / 3.0_dp)
        call nuc%calculate_fundamental_properties()

        ! centre of the scans: the axially symmetric ground state, or with gamma_corr the lower
        ! axially asymmetric minimum (eps2_tri, eps4_tri, gamma_tri), eps3 = eps6 = 0 (Sec. 2.11)
        if (gamma_corr .and. dE_gamma < 0.0_dp) then
            c2 = eps2_tri
            cg = gamma_tri
            c3 = 0.0_dp
            c4 = eps4_tri
            c6 = 0.0_dp
            call calculate(c2, cg, c3, c4, c6, .false., ec)
            print '(a, 2f8.3, f8.2)', " --- zero-point energy at the axially asymmetric minimum eps2, eps4, gamma = ", &
                  c2, c4, cg
        else
            c2 = eps2
            cg = gamma_deg
            c3 = eps3
            c4 = eps4
            c6 = eps6
            ec = e_gs
        end if
        ! inertia: linear in gamma between the prolate (gamma = 0) and oblate (gamma = 60 deg, the
        ! same shape as -eps2 at gamma = 0) axis values; FRDM2012 interpolates but gives no formula
        w = min(1.0_dp, max(0.0_dp, abs(cg) / 60.0_dp))
        B_e2 = (1.0_dp - w) * B_eps2_irr(nuc, c2) + w * B_eps2_irr(nuc, -c2)
        B_g = (1.0_dp - w) * B_gamma_irr(nuc, c2) + w * B_gamma_irr(nuc, -c2)

        E7(4) = ec
        do k = -3, 3
            if (k /= 0) call calculate(c2 + k * h_eps, cg, c3, c4, c6, .false., E7(k + 4))
        end do
        print '(a)', " --- zero-point energy (Sec. 2.11) [MeV]"
        print '(a, 7f10.4)', "   E_pot(eps2 - 0.15 .. eps2 + 0.15)     : ", E7
        if (stiffness_fit(E7, h_eps) > 0.0_dp) then
            e0_eps2 = zero_point_energy(stiffness_fit(E7, h_eps), B_e2)
        else
            print '(a)', "   warning: C_eps2 <= 0, the shape is not a minimum in eps2; E_0,eps2 = 0"
            e0_eps2 = 0.0_dp
        end if

        if (abs(c2) < eps2_gamma_min) then
            e0_gamma = e0_eps2
        else
            do k = -3, 3
                if (k /= 0) call calculate(c2, cg + k * h_gam_deg, c3, c4, c6, .false., E7(k + 4))
            end do
            print '(a, 7f10.4)', "   E_pot(gamma - 15 .. gamma + 15 deg)   : ", E7
            if (stiffness_fit(E7, h_gam_deg * pi / 180.0_dp) > 0.0_dp) then
                e0_gamma = zero_point_energy(stiffness_fit(E7, h_gam_deg * pi / 180.0_dp), B_g)
            else
                print '(a)', "   warning: C_gamma <= 0, the shape is not a minimum in gamma; E_0,gamma = E_0,eps2"
                e0_gamma = e0_eps2
            end if
        end if

        E_zp = e0_eps2 + e0_gamma
        M_th = e_gs + dE_gamma + E_zp
        E_bind = M_H * Z + M_n * N - M_th
        B_A = E_bind / (Z + N)
        print '(a, f12.4)', "   E_0,eps2              : ", e0_eps2
        if (abs(c2) < eps2_gamma_min) then
            print '(a, f12.4, a)', "   E_0,gamma             : ", e0_gamma, "   (= E_0,eps2, |eps2| < 0.17)"
        else
            print '(a, f12.4)', "   E_0,gamma             : ", e0_gamma
        end if
        print '(a, f12.4)', "   E_zp                  : ", E_zp
        print '(a)', " --- result with the zero-point energy [MeV]"
        print '(a, f12.4)', "   E_mac (ground state)  : ", e_mac_gs
        if (gamma_corr) print '(a, f12.4)', "   dE_gamma              : ", dE_gamma
        print '(a, f12.4)', "   E_s+p (ground state)  : ", e_sp_gs + dE_gamma
        print '(a, f12.4)', "   E_zp                  : ", E_zp
        print '(a, f12.4)', "   mass excess M_th      : ", M_th
        print '(a, f12.4)', "   binding energy B      : ", E_bind
        print '(a, f12.4)', "   B / A                 : ", B_A
    end subroutine add_zero_point

    subroutine calculate(e2_, gam_, e3_, e4_, e6_, verbose, e_pot)
        ! FRLDM + shell + pairing at one deformation; e_pot = M_th (mass excess, MeV)
        ! 【日本語】
        ! 【目的】1 つの変形 (e2_, gam_ [度], e3_, e4_, e6_) で M_th を計算し, e_pot に返す.
        ! verbose = .true. なら各項を表示する.
        ! 【手順】1. nucleus に Z, N と変形を入れ, 半径 R_a の epsilon 形状を作る.
        !         2. frldm_mod で E_mac (use_grid なら格子を用意して B_1, B_3 を格子で計算).
        !         3. shell_bcs_mod で E_shell + E_pair.  4. M_th = E_mac + E_s+p, B = Z M_H + N M_n - M_th.
        real(dp), intent(in) :: e2_, gam_, e3_, e4_, e6_
        logical, intent(in) :: verbose
        real(dp), intent(out) :: e_pot
        type(nucleus_property) :: nucleus
        type(grid_type) :: g_mod
        type(epsilon_shape) :: shape
        real(dp) :: M_th, B
        integer :: t0, t1, rate

        call system_clock(t0, rate)
        nucleus%Z = Z
        nucleus%N = N
        nucleus%semi1 = nucleus%R0 * (Z + N)**(1.0_dp / 3.0_dp)
        nucleus%epsilon2 = e2_
        nucleus%gamma_deg = gam_
        nucleus%epsilon3 = e3_
        nucleus%epsilon4 = e4_
        nucleus%epsilon6 = e6_
        call nucleus%calculate_fundamental_properties()
        shape = epsilon_shape_from(nucleus%R_a, e2_, gam_ * pi / 180.0_dp, e3_, e4_, e6_)
        eps1 = shape%eps1

        ! macroscopic part
        frldm%verbose = .false.
        if (use_grid) then
            g_mod%h_x = h
            g_mod%h_y = h
            g_mod%h_z = h
            g_mod%n_times = n_times
            call g_mod%initialize_grid(nucleus)
            allocate(g_mod%density_index3D(g_mod%n_x_points, g_mod%n_y_points, g_mod%n_z_points))
            call g_mod%inside_outside_nucleus3D(nucleus, g_mod%density_index3D)
            call frldm%calculate_frldm_energy(nucleus, shape, frldm%E_frldm, g_mod)
        else
            call frldm%calculate_frldm_energy(nucleus, shape, frldm%E_frldm)
        end if

        ! microscopic part
        call shell_bcs_calculation(nucleus, mv, res, n_gh, trim(pairing))

        M_th = frldm%E_frldm + res%e_micro
        B = M_H * Z + M_n * N - M_th
        e_pot = M_th
        call system_clock(t1)
        if (.not. verbose) return

        print *
        print '(a, i4, a, i4, a, i4)', " ===== Z = ", Z, "  N = ", N, "  A = ", Z + N
        print '(a, 5f9.4)', " eps2, gamma [deg], eps3, eps4, eps6  : ", e2_, gam_, e3_, e4_, e6_
        print '(a, f12.8)', " eps1 (centre of mass at the origin) : ", eps1
        print '(a, 3f10.6)', " B_s, B_1, B_3                        : ", frldm%B_s, frldm%B_1, frldm%B_3
        print '(a, 2f10.4)', " R_pot [fm], Strutinsky range [MeV]   : ", mv%R_pot, res%gamma_S
        print '(a)', " --- macroscopic energy (FRLDM, Eq. 62) [MeV]"
        print '(a, f12.4)', "   M_H Z + M_n N         : ", frldm%E_mass
        print '(a, f12.4)', "   volume                : ", frldm%E_v
        print '(a, f12.4)', "   surface               : ", frldm%E_s
        print '(a, f12.4)', "   a0                    : ", frldm%E_a0
        print '(a, f12.4)', "   Coulomb               : ", frldm%E_c
        print '(a, f12.4)', "   Coulomb exchange      : ", frldm%E_cex
        print '(a, f12.4)', "   proton form factor    : ", frldm%E_pff
        print '(a, f12.4)', "   charge asymmetry      : ", frldm%E_ca
        print '(a, f12.4)', "   Wigner                : ", frldm%E_W
        print '(a, f12.4)', "   average pairing       : ", frldm%E_pair
        print '(a, f12.4)', "   electron binding      : ", frldm%E_el
        print '(a, f12.4)', "   E_mac                 : ", frldm%E_frldm
        print '(a, a, a)', " --- microscopic corrections (Strutinsky + ", trim(pairing), ") [MeV]"
        call report("neutrons", res%neutron)
        call report("protons ", res%proton)
        print '(a, f12.4)', "   E_shell               : ", res%e_shell
        print '(a, f12.4)', "   E_pair                : ", res%e_pair
        print '(a, f12.4)', "   E_s+p                 : ", res%e_micro
        print '(a)', " --- result [MeV]"
        print '(a, f12.4)', "   mass excess M_th      : ", M_th
        print '(a, f12.4)', "   binding energy B      : ", B
        print '(a, f12.4)', "   B / A                 : ", B / (Z + N)
        print '(a, f8.2, a)', "   time: ", real(t1 - t0, dp) / rate, " s"
    end subroutine calculate

    ! 【目的】中性子または陽子の殻補正・対補正の内訳を 1 行で表示する.
    subroutine report(name, nc)
        character(*), intent(in) :: name
        type(nucleon_correction), intent(in) :: nc
        print '(3x, a, a, f9.3, a, f7.3, a, f7.3, a, f7.3, a, f8.3)', name, ": E_shell ", nc%e_shell, &
              "  Delta_G ", nc%delta_G, "  Delta ", nc%delta, "  lambda2 ", nc%lambda2, "  E_pair ", nc%e_pair
    end subroutine report

end program main
