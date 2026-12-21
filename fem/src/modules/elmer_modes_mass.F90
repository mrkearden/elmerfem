program elmer_to_ccx
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    implicit none

    real(real64), parameter :: PI = 3.14159265358979323846_real64
    integer, parameter :: MAX_MODES = 100

    ! Configuration variables
    character(len=256) :: input_cfg    = "input.nml"
    character(len=256) :: mass_file    = "mass_matrix.dat"
    character(len=256) :: log_file     = "log.txt"
    character(len=256) :: vtu_file     = "res/modes_t0001.vtu"
    character(len=256) :: dat_file     = "elmer_modes.dat"
    character(len=256) :: nrl_vtu_file = "nrl_results.vtu"
    integer            :: n_primary_nodes    = 0
    logical            :: print_eigenvectors = .true.
    logical            :: print_nrl_dat      = .true.

    ! Custom 1D Response Spectrum Parameters (e.g. Earthquake)
    logical            :: use_custom_spectrum = .false.
    character(len=256) :: spectrum_file       = "earthquake_spectrum.txt"
    integer            :: shock_dir           = 1          ! 1=X, 2=Y, 3=Z
    character(len=16)  :: interp_type         = "loglog"   ! "loglog" or "linear"
    character(len=16)  :: comb_method         = "SRSS"     ! "SRSS" or "NRL"
    real(real64)       :: spectrum_scale      = 1.0_real64 ! Scale factor to model accel units (e.g. 386.09 for IPS from g)

    ! NRL 1396 Shock Parameters (default: Submarine Hull-Mounted, Table I)
    real(real64) :: acca = 10.4_real64, accb = 480.0_real64, accc = 20.0_real64, accd = 0.0_real64
    real(real64) :: acc1 = 0.4_real64,  acc2 = 1.0_real64,   acc3 = 1.0_real64
    real(real64) :: vela = 20.0_real64, velb = 480.0_real64, velc = 100.0_real64
    real(real64) :: vel1 = 0.4_real64,  vel2 = 1.0_real64,   vel3 = 1.0_real64
    real(real64) :: g_accel = 386.0_real64, min_da = 2316.0_real64
    real(real64) :: mass_to_lbf = 386.0_real64

    ! Custom spectrum table arrays
    integer :: n_spec = 0
    real(real64), allocatable :: spec_freq(:), spec_sa(:)

    ! Modal & mesh data
    integer :: n_modes = 0, n_points = 0, n_cells = 0, n_dofs = 0, nnz_mass = 0
    real(real64) :: eig_val(MAX_MODES), omega(MAX_MODES), freq_hz(MAX_MODES)

    real(real64), allocatable :: pts_xyz(:,:)
    integer(int32), allocatable :: cell_conn(:), cell_offs(:), cell_types(:)

    real(real64), allocatable :: u_modes(:,:,:), theta_modes(:,:,:)

    ! Sparse COO global mass matrix from Elmer
    integer, allocatable :: m_row(:), m_col(:)
    real(real64), allocatable :: m_val(:)
    real(real64), allocatable :: phi(:), m_phi(:), r_vec(:,:)
    real(real64), allocatable :: lumped_mass(:,:)
    real(real64) :: total_mass_xyz(3)

    ! Participation factors, effective modal mass, and shock arrays
    real(real64) :: gen_mass, max_u
    real(real64) :: L_dof(6)
    real(real64) :: pf(6, MAX_MODES), em(6, MAX_MODES), tot_em(6)

    real(real64) :: w_kips, a0, v0, aa, va, da, sa_g
    real(real64) :: acc_dir(3), vel_dir(3)
    real(real64), allocatable :: modal_u(:,:,:,:)
    real(real64), allocatable :: nrl_disp(:,:,:)

    integer :: m, n, d, c, k, r_idx, c_idx, n_out_nodes, d_start, d_end

    if (command_argument_count() >= 1) then
        call get_command_argument(1, input_cfg)
    end if

    call read_input_file(input_cfg, mass_file, log_file, vtu_file, dat_file, &
                         nrl_vtu_file, n_primary_nodes, &
                         print_eigenvectors, print_nrl_dat, &
                         use_custom_spectrum, spectrum_file, shock_dir, &
                         interp_type, comb_method, spectrum_scale, &
                         acca, accb, accc, accd, acc1, acc2, acc3, &
                         vela, velb, velc, vel1, vel2, vel3, &
                         g_accel, min_da, mass_to_lbf)

    if (use_custom_spectrum) then
        if (shock_dir < 1 .or. shock_dir > 3) then
            stop "Error: shock_dir must be 1 (X), 2 (Y), or 3 (Z)"
        end if
        call read_spectrum_file(spectrum_file, n_spec, spec_freq, spec_sa)
    end if

    acc_dir = [acc1, acc2, acc3]
    vel_dir = [vel1, vel2, vel3]

    call read_log_eigenvalues(log_file, n_modes, eig_val)
    if (n_modes == 0) stop "Error: No eigenvalues found in log file"

    do m = 1, n_modes
        omega(m)   = sqrt(max(0.0_real64, eig_val(m)))
        freq_hz(m) = omega(m) / (2.0_real64 * PI)
    end do

    call read_vtu_full(vtu_file, n_modes, n_points, n_cells, &
                       pts_xyz, cell_conn, cell_offs, cell_types, u_modes, theta_modes)

    n_dofs = 6 * n_points
    call read_mass_matrix(mass_file, n_dofs, nnz_mass, m_row, m_col, m_val)

    ! Extract row-summed (lumped) nodal masses from mass_matrix.dat for verification
    allocate(lumped_mass(6, n_points))
    lumped_mass = 0.0_real64
    do k = 1, nnz_mass
        r_idx = m_row(k)
        c_idx = m_col(k)
        if (r_idx >= 1 .and. r_idx <= n_dofs .and. c_idx >= 1 .and. c_idx <= n_dofs) then
            n = (r_idx - 1) / 6 + 1
            d = mod(r_idx - 1, 6) + 1
            if (mod(c_idx - 1, 6) + 1 == d) then
                lumped_mass(d, n) = lumped_mass(d, n) + m_val(k)
            end if
        end if
    end do
    total_mass_xyz(1) = sum(lumped_mass(1, :))
    total_mass_xyz(2) = sum(lumped_mass(2, :))
    total_mass_xyz(3) = sum(lumped_mass(3, :))

    ! Rigid-body influence vectors r_vec (6 DOFs: X, Y, Z, RX, RY, RZ)
    allocate(phi(n_dofs), m_phi(n_dofs), r_vec(n_dofs, 6))
    r_vec = 0.0_real64
    do n = 1, n_points
        r_vec(6*(n-1) + 1, 1) = 1.0_real64
        r_vec(6*(n-1) + 2, 2) = 1.0_real64
        r_vec(6*(n-1) + 3, 3) = 1.0_real64

        r_vec(6*(n-1) + 2, 4) = -pts_xyz(3, n)
        r_vec(6*(n-1) + 3, 4) =  pts_xyz(2, n)
        r_vec(6*(n-1) + 4, 4) =  1.0_real64

        r_vec(6*(n-1) + 1, 5) =  pts_xyz(3, n)
        r_vec(6*(n-1) + 3, 5) = -pts_xyz(1, n)
        r_vec(6*(n-1) + 5, 5) =  1.0_real64

        r_vec(6*(n-1) + 1, 6) = -pts_xyz(2, n)
        r_vec(6*(n-1) + 2, 6) =  pts_xyz(1, n)
        r_vec(6*(n-1) + 6, 6) =  1.0_real64
    end do

    if (n_primary_nodes <= 0) then
        n_primary_nodes = n_points
    end if
    n_out_nodes = min(n_primary_nodes, n_points)

    allocate(modal_u(3, n_points, n_modes, 3))
    allocate(nrl_disp(3, n_points, 3))
    modal_u  = 0.0_real64
    nrl_disp = 0.0_real64

    pf     = 0.0_real64
    em     = 0.0_real64
    tot_em = 0.0_real64

    if (use_custom_spectrum) then
        d_start = shock_dir
        d_end   = shock_dir
    else
        d_start = 1
        d_end   = 3
    end if

    do m = 1, n_modes
        max_u = maxval(abs(u_modes(:,:,m)))
        if (max_u > 0.0_real64) then
            u_modes(:,:,m)     = u_modes(:,:,m) / max_u
            theta_modes(:,:,m) = theta_modes(:,:,m) / max_u
        end if

        ! Assemble 6-DOF modal vector phi_m = [u_x, u_y, u_z, theta_x, theta_y, theta_z]
        do n = 1, n_points
            phi(6*(n-1) + 1) = u_modes(1, n, m)
            phi(6*(n-1) + 2) = u_modes(2, n, m)
            phi(6*(n-1) + 3) = u_modes(3, n, m)
            phi(6*(n-1) + 4) = theta_modes(1, n, m)
            phi(6*(n-1) + 5) = theta_modes(2, n, m)
            phi(6*(n-1) + 6) = theta_modes(3, n, m)
        end do

        ! Sparse matrix-vector product: m_phi = M * phi
        m_phi = 0.0_real64
        do k = 1, nnz_mass
            r_idx = m_row(k)
            c_idx = m_col(k)
            if (r_idx >= 1 .and. r_idx <= n_dofs .and. c_idx >= 1 .and. c_idx <= n_dofs) then
                m_phi(r_idx) = m_phi(r_idx) + m_val(k) * phi(c_idx)
            end if
        end do

        ! Generalized mass: phi^T * M * phi
        gen_mass = dot_product(phi, m_phi)

        ! Directional modal excitation factors: phi^T * M * r_d (6 DOFs)
        do d = 1, 6
            L_dof(d) = dot_product(m_phi, r_vec(:, d))
        end do

        if (gen_mass > 1.0e-20_real64) then
            do d = 1, 6
                pf(d, m) = L_dof(d) / gen_mass
                em(d, m) = (L_dof(d)**2) / gen_mass
            end do
        else
            pf(:, m) = 0.0_real64
            em(:, m) = 0.0_real64
        end if

        tot_em = tot_em + em(:, m)

        do d = d_start, d_end
            if (use_custom_spectrum) then
                sa_g = interpolate_spectrum(freq_hz(m), spec_freq, spec_sa, interp_type)
                da   = sa_g * spectrum_scale
            else
                w_kips = (em(d, m) * mass_to_lbf) / 1000.0_real64

                a0 = acca * ((accb + w_kips) / (accc + w_kips)) + accd
                v0 = vela * ((velb + w_kips) / (velc + w_kips))

                aa = acc_dir(d) * a0
                va = vel_dir(d) * v0

                da = min(aa * g_accel, va * omega(m))
                if (da < min_da) da = min_da
            end if

            if (omega(m) > 1.0e-12_real64) then
                do n = 1, n_points
                    modal_u(:, n, m, d) = pf(d, m) * (da / (omega(m)**2)) * u_modes(:, n, m)
                end do
            end if
        end do
    end do

    do d = d_start, d_end
        do n = 1, n_points
            do c = 1, 3
                if (use_custom_spectrum .and. trim(adjustl(comb_method)) == "SRSS") then
                    nrl_disp(c, n, d) = srss_combine(modal_u(c, n, 1:n_modes, d))
                else
                    nrl_disp(c, n, d) = nrl_combine(modal_u(c, n, 1:n_modes, d))
                end if
            end do
        end do
    end do

    call write_ccx_dat(dat_file, n_modes, n_out_nodes, print_eigenvectors, print_nrl_dat, &
                       use_custom_spectrum, shock_dir, comb_method, &
                       eig_val, omega, freq_hz, pf, em, tot_em, u_modes, theta_modes, nrl_disp)

    call write_nrl_vtu(nrl_vtu_file, n_points, n_cells, use_custom_spectrum, shock_dir, &
                       pts_xyz, cell_conn, cell_offs, cell_types, nrl_disp)

    print *, "Successfully read Elmer mass matrix file    :", trim(mass_file)
    print *, "Non-zero mass matrix entries read           :", nnz_mass
    print *, "Active Mass in mass_matrix.dat (X, Y, Z)    :", total_mass_xyz(1), total_mass_xyz(2), total_mass_xyz(3)
    print *, "Captured Effective Modal Mass (X, Y, Z)     :", tot_em(1), tot_em(2), tot_em(3)
    if (use_custom_spectrum) then
        print *, "Custom 1D Spectrum File                     :", trim(spectrum_file)
        print *, "Excitation Direction (1=X, 2=Y, 3=Z)        :", shock_dir
        print *, "Interpolation / Combination Method          :", trim(interp_type), " / ", trim(comb_method)
    end if
    print *, "Successfully generated CalculiX .dat output :", trim(dat_file)
    print *, "Successfully generated Shock .vtu output    :", trim(nrl_vtu_file)

contains

    pure real(real64) function srss_combine(vals)
        real(real64), intent(in) :: vals(:)
        srss_combine = sqrt(sum(vals**2))
    end function srss_combine

    pure real(real64) function nrl_combine(vals)
        real(real64), intent(in) :: vals(:)
        integer :: i, idx_max
        real(real64) :: max_val, sum_sq

        max_val = 0.0_real64
        idx_max = 1
        do i = 1, size(vals)
            if (abs(vals(i)) > max_val) then
                max_val = abs(vals(i))
                idx_max = i
            end if
        end do

        sum_sq = 0.0_real64
        do i = 1, size(vals)
            if (i /= idx_max) then
                sum_sq = sum_sq + vals(i)**2
            end if
        end do

        nrl_combine = max_val + sqrt(sum_sq)
    end function nrl_combine

    real(real64) function interpolate_spectrum(f_target, f_arr, sa_arr, mode_str)
        real(real64), intent(in) :: f_target
        real(real64), intent(in) :: f_arr(:), sa_arr(:)
        character(len=*), intent(in) :: mode_str

        integer :: n_pts, i
        real(real64) :: f1, f2, s1, s2, t, lf, lf1, lf2, ls1, ls2

        n_pts = size(f_arr)
        if (n_pts == 1 .or. f_target <= f_arr(1)) then
            interpolate_spectrum = sa_arr(1)
            return
        end if
        if (f_target >= f_arr(n_pts)) then
            interpolate_spectrum = sa_arr(n_pts)
            return
        end if

        do i = 1, n_pts - 1
            if (f_target >= f_arr(i) .and. f_target <= f_arr(i+1)) then
                f1 = f_arr(i);  f2 = f_arr(i+1)
                s1 = sa_arr(i); s2 = sa_arr(i+1)

                if (abs(f2 - f1) < 1.0e-15_real64) then
                    interpolate_spectrum = s1
                    return
                end if

                if (trim(adjustl(mode_str)) == "loglog" .and. &
                    f1 > 0.0_real64 .and. f2 > 0.0_real64 .and. &
                    s1 > 0.0_real64 .and. s2 > 0.0_real64) then
                    lf  = log10(f_target)
                    lf1 = log10(f1)
                    lf2 = log10(f2)
                    ls1 = log10(s1)
                    ls2 = log10(s2)
                    t = (lf - lf1) / (lf2 - lf1)
                    interpolate_spectrum = 10.0_real64**(ls1 + t * (ls2 - ls1))
                else
                    t = (f_target - f1) / (f2 - f1)
                    interpolate_spectrum = s1 + t * (s2 - s1)
                end if
                return
            end if
        end do

        interpolate_spectrum = sa_arr(n_pts)
    end function interpolate_spectrum

    subroutine read_spectrum_file(fname, n_pts, f_arr, sa_arr)
        character(len=*), intent(in) :: fname
        integer, intent(out) :: n_pts
        real(real64), allocatable, intent(out) :: f_arr(:), sa_arr(:)

        integer :: u, ios, count, i, j
        real(real64) :: f_val, sa_val, tmp_f, tmp_sa
        character(len=512) :: line
        logical :: file_exists

        inquire(file=trim(fname), exist=file_exists)
        if (.not. file_exists) then
            print *, "Error: Custom spectrum file not found: ", trim(fname)
            stop 1
        end if

        open(newunit=u, file=trim(fname), status="old", action="read", iostat=ios)
        if (ios /= 0) stop "Error opening custom spectrum file"

        count = 0
        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '!' .or. line(1:1) == '#' .or. line(1:1) == '%') cycle
            read(line, *, iostat=ios) f_val, sa_val
            if (ios == 0) count = count + 1
        end do

        if (count == 0) stop "Error: No valid (Frequency, Sa) pairs found in spectrum file"

        n_pts = count
        allocate(f_arr(n_pts), sa_arr(n_pts))

        rewind(u)
        count = 0
        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '!' .or. line(1:1) == '#' .or. line(1:1) == '%') cycle
            read(line, *, iostat=ios) f_val, sa_val
            if (ios == 0) then
                count = count + 1
                f_arr(count)  = f_val
                sa_arr(count) = sa_val
            end if
        end do
        close(u)

        ! Sort spectrum table in ascending order of frequency
        do i = 1, n_pts - 1
            do j = i + 1, n_pts
                if (f_arr(j) < f_arr(i)) then
                    tmp_f     = f_arr(i);  f_arr(i)  = f_arr(j);  f_arr(j)  = tmp_f
                    tmp_sa    = sa_arr(i); sa_arr(i) = sa_arr(j); sa_arr(j) = tmp_sa
                end if
            end do
        end do
    end subroutine read_spectrum_file

    subroutine read_input_file(cfg_name, mass_f, log_f, vtu_f, dat_f, nrl_vtu_f, n_prim, &
                               prt_eig, prt_nrl, &
                               use_cust, spec_f, s_dir, i_type, c_meth, s_scale, &
                               p_acca, p_accb, p_accc, p_accd, p_acc1, p_acc2, p_acc3, &
                               p_vela, p_velb, p_velc, p_vel1, p_vel2, p_vel3, &
                               p_g, p_minda, p_m2lbf)
        character(len=*), intent(in)    :: cfg_name
        character(len=*), intent(inout) :: mass_f, log_f, vtu_f, dat_f, nrl_vtu_f, spec_f
        character(len=*), intent(inout) :: i_type, c_meth
        integer,          intent(inout) :: n_prim, s_dir
        logical,          intent(inout) :: prt_eig, prt_nrl, use_cust
        real(real64),     intent(inout) :: s_scale
        real(real64),     intent(inout) :: p_acca, p_accb, p_accc, p_accd
        real(real64),     intent(inout) :: p_acc1, p_acc2, p_acc3
        real(real64),     intent(inout) :: p_vela, p_velb, p_velc
        real(real64),     intent(inout) :: p_vel1, p_vel2, p_vel3
        real(real64),     intent(inout) :: p_g, p_minda, p_m2lbf

        integer :: u, ios
        logical :: file_exists
        character(len=256) :: iomsg_str
        character(len=256) :: mass_file, mass_matrix_file, sif_file, log_file
        character(len=256) :: vtu_file, dat_file, nrl_vtu_file, spectrum_file
        character(len=16)  :: interp_type, comb_method
        integer :: n_primary_nodes, shock_dir
        logical :: print_eigenvectors, print_nrl_dat, use_custom_spectrum
        real(real64) :: spectrum_scale
        real(real64) :: acca, accb, accc, accd, acc1, acc2, acc3
        real(real64) :: vela, velb, velc, vel1, vel2, vel3, g_accel, min_da, mass_to_lbf

        namelist /files/ mass_file, mass_matrix_file, sif_file, log_file, &
                         vtu_file, dat_file, nrl_vtu_file, n_primary_nodes, &
                         print_eigenvectors, print_nrl_dat
        namelist /spectrum_params/ use_custom_spectrum, spectrum_file, shock_dir, &
                                   interp_type, comb_method, spectrum_scale
        namelist /nrl_params/ acca, accb, accc, accd, acc1, acc2, acc3, &
                              vela, velb, velc, vel1, vel2, vel3, g_accel, min_da, mass_to_lbf

        mass_file = mass_f
        mass_matrix_file = ""
        sif_file = "case.sif"
        log_file = log_f
        vtu_file = vtu_f
        dat_file = dat_f
        nrl_vtu_file = nrl_vtu_f
        n_primary_nodes = n_prim
        print_eigenvectors = prt_eig
        print_nrl_dat = prt_nrl

        use_custom_spectrum = use_cust
        spectrum_file       = spec_f
        shock_dir           = s_dir
        interp_type         = i_type
        comb_method         = c_meth
        spectrum_scale      = s_scale

        acca = p_acca; accb = p_accb; accc = p_accc; accd = p_accd
        acc1 = p_acc1; acc2 = p_acc2; acc3 = p_acc3
        vela = p_vela; velb = p_velb; velc = p_velc
        vel1 = p_vel1; vel2 = p_vel2; vel3 = p_vel3
        g_accel = p_g; min_da = p_minda; mass_to_lbf = p_m2lbf

        inquire(file=trim(cfg_name), exist=file_exists)
        if (.not. file_exists) then
            print *, "Error: Input file not found: ", trim(cfg_name)
            stop 1
        end if

        open(newunit=u, file=trim(cfg_name), status="old", action="read", iostat=ios)
        if (ios /= 0) stop "Error opening input file"

        iomsg_str = ""
        read(u, nml=files, iostat=ios, iomsg=iomsg_str)
        if (ios /= 0) then
            print *, "Error parsing &files namelist (iostat=", ios, "): ", trim(iomsg_str)
            stop 1
        end if

        if (len_trim(mass_matrix_file) > 0 .and. mass_file == mass_f) then
            mass_file = mass_matrix_file
        end if

        rewind(u)
        iomsg_str = ""
        read(u, nml=spectrum_params, iostat=ios, iomsg=iomsg_str)
        if (ios > 0) then
            print *, "Error parsing &spectrum_params namelist (iostat=", ios, "): ", trim(iomsg_str)
            stop 1
        end if

        rewind(u)
        iomsg_str = ""
        read(u, nml=nrl_params, iostat=ios, iomsg=iomsg_str)
        if (ios > 0) then
            print *, "Error parsing &nrl_params namelist (iostat=", ios, "): ", trim(iomsg_str)
            stop 1
        end if
        close(u)

        mass_f = mass_file; log_f = log_file; vtu_f = vtu_file
        dat_f = dat_file; nrl_vtu_f = nrl_vtu_file; n_prim = n_primary_nodes
        prt_eig = print_eigenvectors; prt_nrl = print_nrl_dat

        use_cust = use_custom_spectrum
        spec_f   = spectrum_file
        s_dir    = shock_dir
        i_type   = interp_type
        c_meth   = comb_method
        s_scale  = spectrum_scale

        p_acca = acca; p_accb = accb; p_accc = accc; p_accd = accd
        p_acc1 = acc1; p_acc2 = acc2; p_acc3 = acc3
        p_vela = vela; p_velb = velb; p_velc = velc
        p_vel1 = vel1; p_vel2 = vel2; p_vel3 = vel3
        p_g = g_accel; p_minda = min_da; p_m2lbf = mass_to_lbf
    end subroutine read_input_file

    subroutine read_mass_matrix(fname, expected_dofs, nnz, rows, cols, vals)
        character(len=*), intent(in) :: fname
        integer, intent(in) :: expected_dofs
        integer, intent(out) :: nnz
        integer, allocatable, intent(out) :: rows(:), cols(:)
        real(real64), allocatable, intent(out) :: vals(:)

        integer :: u, ios, r, c, count, max_dof, mm_rows, mm_cols, mm_nnz
        real(real64) :: v
        character(len=512) :: line
        logical :: file_exists, is_mm_header_skipped

        inquire(file=trim(fname), exist=file_exists)
        if (.not. file_exists) then
            print *, "Error: Mass matrix file not found: ", trim(fname)
            stop 1
        end if

        open(newunit=u, file=trim(fname), status="old", action="read", iostat=ios)
        if (ios /= 0) stop "Error opening mass matrix file"

        count = 0
        is_mm_header_skipped = .false.
        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '!' .or. line(1:1) == '#' .or. line(1:1) == '%') cycle

            if (.not. is_mm_header_skipped) then
                read(line, *, iostat=ios) mm_rows, mm_cols, mm_nnz
                if (ios == 0 .and. index(line, '.') == 0 .and. &
                    index(line, 'E') == 0 .and. index(line, 'e') == 0 .and. &
                    index(line, 'D') == 0 .and. index(line, 'd') == 0) then
                    is_mm_header_skipped = .true.
                    cycle
                end if
                is_mm_header_skipped = .true.
            end if

            read(line, *, iostat=ios) r, c, v
            if (ios == 0) count = count + 1
        end do

        if (count == 0) stop "Error: No valid entries found in mass matrix file"

        nnz = count
        allocate(rows(nnz), cols(nnz), vals(nnz))

        rewind(u)
        count = 0
        max_dof = 0
        is_mm_header_skipped = .false.
        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '!' .or. line(1:1) == '#' .or. line(1:1) == '%') cycle

            if (.not. is_mm_header_skipped) then
                read(line, *, iostat=ios) mm_rows, mm_cols, mm_nnz
                if (ios == 0 .and. index(line, '.') == 0 .and. &
                    index(line, 'E') == 0 .and. index(line, 'e') == 0 .and. &
                    index(line, 'D') == 0 .and. index(line, 'd') == 0) then
                    is_mm_header_skipped = .true.
                    cycle
                end if
                is_mm_header_skipped = .true.
            end if

            read(line, *, iostat=ios) r, c, v
            if (ios == 0) then
                count = count + 1
                rows(count) = r
                cols(count) = c
                vals(count) = v
                if (r > max_dof) max_dof = r
                if (c > max_dof) max_dof = c
            end if
        end do
        close(u)

        if (max_dof > expected_dofs) then
            print *, "Warning: Mass matrix max DOF (", max_dof, ") exceeds 6*n_points (", expected_dofs, ")"
        end if
    end subroutine read_mass_matrix

    subroutine read_log_eigenvalues(fname, n_m, evals)
        character(len=*), intent(in) :: fname
        integer, intent(out) :: n_m
        real(real64), intent(out) :: evals(:)

        integer :: u, ios, idx_colon
        character(len=512) :: line
        real(real64) :: re_val, im_val
        logical :: in_block

        n_m = 0
        in_block = .false.
        open(newunit=u, file=trim(fname), status="old", action="read", iostat=ios)
        if (ios /= 0) stop "Error opening log file"

        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit

            if (index(line, "EigenSolve: Computed") > 0 .and. &
                index(line, "Eigen Values") > 0) then
                in_block = .true.
                cycle
            end if

            if (in_block) then
                if (index(line, "--------") > 0) then
                    in_block = .false.
                    exit
                end if
                idx_colon = index(line, ":")
                if (idx_colon > 0) then
                    idx_colon = index(line(idx_colon+1:), ":") + idx_colon
                    if (idx_colon > 0) then
                        read(line(idx_colon+1:), *, iostat=ios) re_val, im_val
                        if (ios == 0) then
                            n_m = n_m + 1
                            evals(n_m) = re_val
                        end if
                    end if
                end if
            end if
        end do
        close(u)
    end subroutine read_log_eigenvalues

    subroutine read_vtu_full(fname, n_m, n_pts, n_cls, pts, conn, offs, types, u_arr, th_arr)
        character(len=*), intent(in) :: fname
        integer, intent(in) :: n_m
        integer, intent(out) :: n_pts, n_cls
        real(real64), allocatable, intent(out) :: pts(:,:)
        integer(int32), allocatable, intent(out) :: conn(:), offs(:), types(:)
        real(real64), allocatable, intent(out) :: u_arr(:,:,:), th_arr(:,:,:)

        integer :: u, ios, m, section
        character(len=512) :: line, target_name
        character(len=13) :: tag_buf
        character(len=1) :: ch
        integer(int64) :: pos, data_start
        integer(int64) :: p_off, c_off, o_off, t_off, u_off(MAX_MODES), th_off(MAX_MODES)
        integer(int32) :: byte_len, n_conn_vals
        integer(int64), allocatable :: conn64(:), offs64(:), types64(:)
        integer(kind=1), allocatable :: types8(:)
        logical :: found_tag, conn_is_64, offs_is_64, types_is_64, types_is_32

        n_pts = 0; n_cls = 0
        p_off = -1; c_off = -1; o_off = -1; t_off = -1
        u_off = -1; th_off = -1
        section = 0
        conn_is_64 = .false.
        offs_is_64 = .false.
        types_is_64 = .false.
        types_is_32 = .false.

        open(newunit=u, file=trim(fname), status="old", action="read", iostat=ios)
        if (ios /= 0) stop "Error opening vtu file"

        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit

            if (index(line, "NumberOfPoints=") > 0) then
                call extract_xml_int(line, "NumberOfPoints=", n_pts)
            end if
            if (index(line, "NumberOfCells=") > 0) then
                call extract_xml_int(line, "NumberOfCells=", n_cls)
            end if

            if (index(line, "<Points>") > 0)    section = 1
            if (index(line, "<Cells>") > 0)     section = 2
            if (index(line, "<PointData") > 0) section = 3

            if (section == 1 .and. index(line, 'offset="') > 0) then
                call extract_xml_int64(line, 'offset="', p_off)
            else if (section == 2) then
                if (index(line, 'Name="connectivity"') > 0) then
                    call extract_xml_int64(line, 'offset="', c_off)
                    conn_is_64 = (index(line, 'type="Int64"') > 0)
                end if
                if (index(line, 'Name="offsets"') > 0) then
                    call extract_xml_int64(line, 'offset="', o_off)
                    offs_is_64 = (index(line, 'type="Int64"') > 0)
                end if
                if (index(line, 'Name="types"') > 0) then
                    call extract_xml_int64(line, 'offset="', t_off)
                    types_is_64 = (index(line, 'type="Int64"') > 0)
                    types_is_32 = (index(line, 'type="Int32"') > 0 .or. index(line, 'type="UInt32"') > 0)
                end if
            else if (section == 3) then
                do m = 1, n_m
                    write(target_name, '(A,I0,A)') 'Name="u EigenMode', m, '"'
                    if (index(line, trim(target_name)) > 0) then
                        call extract_xml_int64(line, 'offset="', u_off(m))
                    end if

                    write(target_name, '(A,I0,A)') 'Name="theta EigenMode', m, '"'
                    if (index(line, trim(target_name)) > 0) then
                        call extract_xml_int64(line, 'offset="', th_off(m))
                    end if
                end do
            end if

            if (index(line, "<AppendedData") > 0) exit
        end do
        close(u)

        if (n_pts <= 0 .or. n_cls <= 0) then
            stop "Error parsing NumberOfPoints/NumberOfCells from VTU"
        end if

        allocate(pts(3, n_pts), offs(n_cls), types(n_cls))
        allocate(u_arr(3, n_pts, n_m), th_arr(3, n_pts, n_m))

        open(newunit=u, file=trim(fname), access="stream", form="unformatted", &
             status="old", action="read", iostat=ios)
        if (ios /= 0) stop "Error opening vtu stream"

        pos = 1_int64
        found_tag = .false.
        data_start = -1_int64
        do
            read(u, pos=pos, iostat=ios) tag_buf
            if (ios /= 0) exit
            if (tag_buf == "<AppendedData") then
                found_tag = .true.
                pos = pos + 13_int64
                exit
            end if
            pos = pos + 1_int64
        end do
        if (.not. found_tag) stop "Error: <AppendedData not found"

        do
            read(u, pos=pos, iostat=ios) ch
            if (ios /= 0) exit
            if (ch == "_") then
                data_start = pos + 1_int64
                exit
            end if
            pos = pos + 1_int64
        end do
        if (data_start < 0) stop "Error: '_' after <AppendedData not found"

        read(u, pos=data_start + p_off) byte_len, pts

        if (types_is_64) then
            allocate(types64(n_cls))
            read(u, pos=data_start + t_off) byte_len, types64
            types = int(types64, int32)
            deallocate(types64)
        else if (types_is_32) then
            read(u, pos=data_start + t_off) byte_len, types
        else
            allocate(types8(n_cls))
            read(u, pos=data_start + t_off) byte_len, types8
            types = int(types8, int32)
            deallocate(types8)
        end if

        if (offs_is_64) then
            allocate(offs64(n_cls))
            read(u, pos=data_start + o_off) byte_len, offs64
            offs = int(offs64, int32)
            deallocate(offs64)
        else
            read(u, pos=data_start + o_off) byte_len, offs
        end if

        read(u, pos=data_start + c_off) byte_len
        if (conn_is_64) then
            n_conn_vals = byte_len / 8
            allocate(conn64(n_conn_vals), conn(n_conn_vals))
            read(u, pos=data_start + c_off + 4_int64) conn64
            conn = int(conn64, int32)
            deallocate(conn64)
        else
            n_conn_vals = byte_len / 4
            allocate(conn(n_conn_vals))
            read(u, pos=data_start + c_off + 4_int64) conn
        end if

        do m = 1, n_m
            if (u_off(m) >= 0)  read(u, pos=data_start + u_off(m))  byte_len, u_arr(:,:,m)
            if (th_off(m) >= 0) read(u, pos=data_start + th_off(m)) byte_len, th_arr(:,:,m)
        end do
        close(u)
    end subroutine read_vtu_full

    subroutine write_nrl_vtu(fname, n_pts, n_cls, use_cust, s_dir, pts, conn, offs, types, nrl_d)
        character(len=*), intent(in) :: fname
        integer, intent(in) :: n_pts, n_cls, s_dir
        logical, intent(in) :: use_cust
        real(real64), intent(in) :: pts(:,:)
        integer(int32), intent(in) :: conn(:), offs(:), types(:)
        real(real64), intent(in) :: nrl_d(:,:,:)

        integer :: u, i, d, d_s, d_e
        real(real64) :: mag
        character(len=24) :: vec_names(3), mag_names(3)

        if (use_cust) then
            vec_names = [character(len=24) :: "Custom_Disp_Shock_X", &
                                              "Custom_Disp_Shock_Y", &
                                              "Custom_Disp_Shock_Z"]
            mag_names = [character(len=24) :: "Custom_Mag_Shock_X", &
                                              "Custom_Mag_Shock_Y", &
                                              "Custom_Mag_Shock_Z"]
            d_s = s_dir
            d_e = s_dir
        else
            vec_names = [character(len=24) :: "NRL_Disp_Shock_X", &
                                              "NRL_Disp_Shock_Y", &
                                              "NRL_Disp_Shock_Z"]
            mag_names = [character(len=24) :: "NRL_Mag_Shock_X", &
                                              "NRL_Mag_Shock_Y", &
                                              "NRL_Mag_Shock_Z"]
            d_s = 1
            d_e = 3
        end if

        open(newunit=u, file=trim(fname), status="replace", action="write")
        write(u, '(A)') '<?xml version="1.0"?>'
        write(u, '(A)') '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
        write(u, '(A)') '  <UnstructuredGrid>'
        write(u, '(A,I0,A,I0,A)') '    <Piece NumberOfPoints="', n_pts, &
                                  '" NumberOfCells="', n_cls, '">'

        write(u, '(A)') '      <Points>'
        write(u, '(A)') '        <DataArray type="Float64" NumberOfComponents="3" format="ascii">'
        do i = 1, n_pts
            write(u, '(3(1X, ES21.14))') pts(1,i), pts(2,i), pts(3,i)
        end do
        write(u, '(A)') '        </DataArray>'
        write(u, '(A)') '      </Points>'

        write(u, '(A)') '      <Cells>'
        write(u, '(A)') '        <DataArray type="Int32" Name="connectivity" format="ascii">'
        write(u, '(10(1X, I0))') conn
        write(u, '(A)') '        </DataArray>'
        write(u, '(A)') '        <DataArray type="Int32" Name="offsets" format="ascii">'
        write(u, '(10(1X, I0))') offs
        write(u, '(A)') '        </DataArray>'
        write(u, '(A)') '        <DataArray type="UInt8" Name="types" format="ascii">'
        write(u, '(20(1X, I0))') types
        write(u, '(A)') '        </DataArray>'
        write(u, '(A)') '      </Cells>'

        write(u, '(A,A,A)') '      <PointData Vectors="', trim(vec_names(d_s)), '">'
        do d = d_s, d_e
            write(u, '(A,A,A)') '        <DataArray type="Float64" Name="', &
                 trim(vec_names(d)), '" NumberOfComponents="3" format="ascii">'
            do i = 1, n_pts
                write(u, '(3(1X, ES21.14))') nrl_d(1,i,d), nrl_d(2,i,d), nrl_d(3,i,d)
            end do
            write(u, '(A)') '        </DataArray>'

            write(u, '(A,A,A)') '        <DataArray type="Float64" Name="', &
                 trim(mag_names(d)), '" format="ascii">'
            do i = 1, n_pts
                mag = sqrt(nrl_d(1,i,d)**2 + nrl_d(2,i,d)**2 + nrl_d(3,i,d)**2)
                write(u, '(1X, ES21.14)') mag
            end do
            write(u, '(A)') '        </DataArray>'
        end do
        write(u, '(A)') '      </PointData>'

        write(u, '(A)') '    </Piece>'
        write(u, '(A)') '  </UnstructuredGrid>'
        write(u, '(A)') '</VTKFile>'
        close(u)
    end subroutine write_nrl_vtu

    subroutine write_ccx_dat(fname, n_m, n_out, prt_eig, prt_nrl, &
                             use_cust, s_dir, c_meth, &
                             ev, om, fhz, pf_all, em_all, tem_all, u_m, th_m, nrl_d)
        character(len=*), intent(in) :: fname
        integer, intent(in) :: n_m, n_out, s_dir
        logical, intent(in) :: prt_eig, prt_nrl, use_cust
        character(len=*), intent(in) :: c_meth
        real(real64), intent(in) :: ev(:), om(:), fhz(:)
        real(real64), intent(in) :: pf_all(:,:), em_all(:,:), tem_all(6)
        real(real64), intent(in) :: u_m(:,:,:), th_m(:,:,:), nrl_d(:,:,:)
        integer :: u, m, n, d, d_s, d_e
        real(real64) :: mag
        character(len=1) :: dir_labels(3)

        dir_labels = ['X', 'Y', 'Z']

        open(newunit=u, file=trim(fname), status="replace", action="write")
        write(u, '(A)') ""
        write(u, '(A)') "     E I G E N V A L U E   O U T P U T"
        write(u, '(A)') ""
        write(u, '(A)') " MODE NO    EIGENVALUE                       FREQUENCY"
        write(u, '(A)') "                                    REAL PART        IMAGINARY PART"
        write(u, '(A)') "                               (RAD/TIME) (CYCLES/TIME) (RAD/TIME)"
        write(u, '(A)') ""
        do m = 1, n_m
            write(u, '(I8, 4X, E14.7, 2X, E14.7, 2X, E14.7, 2X, E14.7)') &
                m, ev(m), om(m), fhz(m), 0.0_real64
        end do

        write(u, '(A)') ""
        write(u, '(A)') "     P A R T I C I P A T I O N   F A C T O R S"
        write(u, '(A)') ""
        write(u, '(A)') " MODE NO        X              Y              Z              RX             RY             RZ"
        write(u, '(A)') ""
        do m = 1, n_m
            write(u, '(I8, 6(1X, E14.7))') &
                m, pf_all(1,m), pf_all(2,m), pf_all(3,m), pf_all(4,m), pf_all(5,m), pf_all(6,m)
        end do

        write(u, '(A)') ""
        write(u, '(A)') "     E F F E C T I V E   M O D A L   M A S S"
        write(u, '(A)') ""
        write(u, '(A)') " MODE NO        X              Y              Z              RX             RY             RZ"
        write(u, '(A)') ""
        do m = 1, n_m
            write(u, '(I8, 6(1X, E14.7))') &
                m, em_all(1,m), em_all(2,m), em_all(3,m), em_all(4,m), em_all(5,m), em_all(6,m)
        end do
        write(u, '(A8, 6(1X, E14.7))') &
            " TOTAL  ", tem_all(1), tem_all(2), tem_all(3), tem_all(4), tem_all(5), tem_all(6)

        if (prt_eig) then
            do m = 1, n_m
                write(u, '(A)') ""
                write(u, '(A, E14.7)') " displacements (vx,vy,vz) for set NALL and time ", fhz(m)
                write(u, '(A)') ""
                do n = 1, n_out
                    write(u, '(I10, 3(2X, E13.6))') n, u_m(1,n,m), u_m(2,n,m), u_m(3,n,m)
                end do

                write(u, '(A)') ""
                write(u, '(A, E14.7)') " rotations (rx,ry,rz) for set NALL and time ", fhz(m)
                write(u, '(A)') ""
                do n = 1, n_out
                    write(u, '(I10, 3(2X, E13.6))') n, th_m(1,n,m), th_m(2,n,m), th_m(3,n,m)
                end do
            end do
        end if

        if (prt_nrl) then
            write(u, '(A)') ""
            if (use_cust) then
                write(u, '(A, A, A)') "     C U S T O M   S P E C T R U M   D I S P L A C E M E N T S   (", &
                                      trim(adjustl(c_meth)), ")"
                d_s = s_dir
                d_e = s_dir
            else
                write(u, '(A)') "     N R L   1 3 9 6   S H O C K   D I S P L A C E M E N T S"
                d_s = 1
                d_e = 3
            end if

            do d = d_s, d_e
                write(u, '(A)') ""
                write(u, '(A, A)') " displacements (vx,vy,vz,mag) for set NALL and excitation direction ", dir_labels(d)
                write(u, '(A)') "    NODE         VX             VY             VZ             MAG"
                write(u, '(A)') ""
                do n = 1, n_out
                    mag = sqrt(nrl_d(1,n,d)**2 + nrl_d(2,n,d)**2 + nrl_d(3,n,d)**2)
                    write(u, '(I10, 4(2X, E13.6))') n, nrl_d(1,n,d), nrl_d(2,n,d), nrl_d(3,n,d), mag
                end do
            end do
        end if

        close(u)
    end subroutine write_ccx_dat

    subroutine extract_xml_int(str, key, val)
        character(len=*), intent(in) :: str, key
        integer, intent(out) :: val
        integer :: p1, p2
        p1 = index(str, key)
        if (p1 > 0) then
            p1 = p1 + len(key)
            if (str(p1:p1) == '"') p1 = p1 + 1
            p2 = index(str(p1:), '"') + p1 - 2
            read(str(p1:p2), *) val
        end if
    end subroutine extract_xml_int

    subroutine extract_xml_int64(str, key, val)
        character(len=*), intent(in) :: str, key
        integer(int64), intent(out) :: val
        integer :: p1, p2
        p1 = index(str, key)
        if (p1 > 0) then
            p1 = p1 + len(key)
            p2 = index(str(p1:), '"') + p1 - 2
            read(str(p1:p2), *) val
        end if
    end subroutine extract_xml_int64

end program elmer_to_ccx