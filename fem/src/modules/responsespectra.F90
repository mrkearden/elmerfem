SUBROUTINE responsespectra(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  USE, INTRINSIC :: iso_fortran_env, ONLY: real64
  IMPLICIT NONE

  TYPE(Model_t) :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  REAL(KIND=dp), PARAMETER :: TWO_PI = 2.0_dp * 3.14159265358979323846_dp

  TYPE(Solver_t), POINTER :: EigenSolver
  TYPE(Variable_t), POINTER :: EigenVar
  TYPE(Matrix_t), POINTER :: A
  TYPE(ValueList_t), POINTER :: Params, Material
  TYPE(Element_t), POINTER :: Element
  INTEGER, POINTER :: NodeIndexes(:)
  REAL(KIND=dp), POINTER :: DirPtr(:,:)

  CHARACTER(LEN=MAX_NAME_LEN) :: dat_file, spectrum_file, interp_type, comb_method, target_var
  LOGICAL :: use_custom_spectrum, print_eigenvectors, print_nrl_dat, Found
  LOGICAL :: found_eigen, has_nonzero_mass, is_6dof
  INTEGER :: shock_dir, n_primary_nodes, n_out_nodes
  REAL(KIND=dp) :: spectrum_scale
  REAL(KIND=dp) :: acca, accb, accc, accd, acc1, acc2, acc3
  REAL(KIND=dp) :: vela, velb, velc, vel1, vel2, vel3
  REAL(KIND=dp) :: g_accel, min_da, mass_to_lbf

  INTEGER :: s, m, n, d, c, i, j, col, elem_id, a_idx, b_idx, gi, gj
  INTEGER :: n_modes, n_nodes, n_elems, ndofs_per_node, n_dofs, d_start, d_end
  INTEGER :: p_idx, row_u, row_th
  REAL(KIND=dp) :: max_u, gen_mass, w_kips, a0, v0, aa, va, da, sa_g
  REAL(KIND=dp) :: rho, area, i2, i3, jx, L, c_fac
  REAL(KIND=dp) :: x1(3), x2(3), dx(3), e1(3), e2(3), e3(3), dir(3), T(3,3)
  REAL(KIND=dp) :: m_loc(12,12), m_glob(12,12), R_mat(12,12)
  REAL(KIND=dp) :: acc_dir(3), vel_dir(3), L_dof(6), tot_em(6), total_mass_xyz(3)

  INTEGER :: n_spec
  REAL(KIND=dp), ALLOCATABLE :: spec_freq(:), spec_sa(:)
  REAL(KIND=dp), ALLOCATABLE :: eig_val(:), omega(:), freq_hz(:)
  REAL(KIND=dp), ALLOCATABLE :: u_modes(:,:,:), theta_modes(:,:,:)
  REAL(KIND=dp), ALLOCATABLE :: pf(:,:), em(:,:)
  REAL(KIND=dp), ALLOCATABLE :: phi_vec(:), m_phi_vec(:), r_vec(:,:), lumped_mass(:,:)
  REAL(KIND=dp), ALLOCATABLE :: M_beam(:,:)
  REAL(KIND=dp), ALLOCATABLE :: modal_u(:,:,:,:), nrl_disp(:,:,:)

  Params => GetSolverParams()

  ! --- Read Solver Parameters from .sif ---
  target_var = GetString(Params, 'Eigen Solver Variable', Found)
  dat_file   = GetString(Params, 'Output Dat File', Found)
  IF (.NOT. Found) dat_file = 'elmer_modes.dat'

  n_primary_nodes = GetInteger(Params, 'Primary Nodes', Found)
  IF (.NOT. Found) n_primary_nodes = 0

  print_eigenvectors = GetLogical(Params, 'Print Eigenvectors', Found)
  IF (.NOT. Found) print_eigenvectors = .FALSE.

  print_nrl_dat = GetLogical(Params, 'Print Shock Displacements', Found)
  IF (.NOT. Found) print_nrl_dat = .TRUE.

  use_custom_spectrum = GetLogical(Params, 'Use Custom Spectrum', Found)
  IF (.NOT. Found) use_custom_spectrum = .FALSE.

  spectrum_file = GetString(Params, 'Spectrum File', Found)
  IF (.NOT. Found) spectrum_file = 'earthquake_spectrum.txt'

  shock_dir = GetInteger(Params, 'Shock Direction', Found)
  IF (.NOT. Found) shock_dir = 1

  interp_type = GetString(Params, 'Interpolation Type', Found)
  IF (.NOT. Found) interp_type = 'loglog'

  comb_method = GetString(Params, 'Combination Method', Found)
  IF (.NOT. Found) comb_method = 'SRSS'

  spectrum_scale = GetConstReal(Params, 'Spectrum Scale', Found)
  IF (.NOT. Found) spectrum_scale = 1.0_dp

  ! NRL 1396 defaults (Submarine Hull-Mounted Table I)
  acca = GetConstReal(Params, 'ACCA', Found); IF (.NOT. Found) acca = 10.4_dp
  accb = GetConstReal(Params, 'ACCB', Found); IF (.NOT. Found) accb = 480.0_dp
  accc = GetConstReal(Params, 'ACCC', Found); IF (.NOT. Found) accc = 20.0_dp
  accd = GetConstReal(Params, 'ACCD', Found); IF (.NOT. Found) accd = 0.0_dp
  acc1 = GetConstReal(Params, 'ACC1', Found); IF (.NOT. Found) acc1 = 0.4_dp
  acc2 = GetConstReal(Params, 'ACC2', Found); IF (.NOT. Found) acc2 = 1.0_dp
  acc3 = GetConstReal(Params, 'ACC3', Found); IF (.NOT. Found) acc3 = 1.0_dp

  vela = GetConstReal(Params, 'VELA', Found); IF (.NOT. Found) vela = 20.0_dp
  velb = GetConstReal(Params, 'VELB', Found); IF (.NOT. Found) velb = 480.0_dp
  velc = GetConstReal(Params, 'VELC', Found); IF (.NOT. Found) velc = 100.0_dp
  vel1 = GetConstReal(Params, 'VEL1', Found); IF (.NOT. Found) vel1 = 0.4_dp
  vel2 = GetConstReal(Params, 'VEL2', Found); IF (.NOT. Found) vel2 = 1.0_dp
  vel3 = GetConstReal(Params, 'VEL3', Found); IF (.NOT. Found) vel3 = 1.0_dp

  g_accel     = GetConstReal(Params, 'Gravity Acceleration', Found)
  IF (.NOT. Found) g_accel = 386.0_dp
  min_da      = GetConstReal(Params, 'Min Design Acceleration', Found)
  IF (.NOT. Found) min_da = 2316.0_dp
  mass_to_lbf = GetConstReal(Params, 'Mass To Weight Factor', Found)
  IF (.NOT. Found) mass_to_lbf = 386.0_dp

  acc_dir = [acc1, acc2, acc3]
  vel_dir = [vel1, vel2, vel3]

  IF (use_custom_spectrum) THEN
    IF (shock_dir < 1 .OR. shock_dir > 3) THEN
      CALL Fatal('responsespectra', 'Shock Direction must be 1 (X), 2 (Y), or 3 (Z)')
    END IF
    CALL read_spectrum_file(TRIM(spectrum_file), n_spec, spec_freq, spec_sa)
  END IF

  ! --- 1. Locate Structural EigenSolver & Variable in Model ---
  found_eigen = .FALSE.
  NULLIFY(EigenSolver, EigenVar, A)
  DO s = 1, Model % NumberOfSolvers
    EigenVar => Model % Solvers(s) % Variable
    IF (ASSOCIATED(EigenVar)) THEN
      IF (ASSOCIATED(EigenVar % EigenValues) .AND. ASSOCIATED(EigenVar % EigenVectors)) THEN
        IF (SIZE(EigenVar % EigenValues) > 0) THEN
          EigenSolver => Model % Solvers(s)
          A => EigenSolver % Matrix
          found_eigen = .TRUE.
          EXIT
        END IF
      END IF
    END IF
  END DO

  IF (.NOT. found_eigen) THEN
    CALL Fatal('responsespectra', 'No solver with computed EigenValues/EigenVectors found!')
  END IF

  n_modes = SIZE(EigenVar % EigenValues)
  n_nodes = Model % Mesh % NumberOfNodes
  ndofs_per_node = EigenVar % DOFs
  is_6dof = (ndofs_per_node >= 6)
  n_dofs  = 6 * n_nodes

  ALLOCATE(eig_val(n_modes), omega(n_modes), freq_hz(n_modes))
  ALLOCATE(u_modes(3, n_nodes, n_modes), theta_modes(3, n_nodes, n_modes))
  u_modes     = 0.0_dp
  theta_modes = 0.0_dp

  DO m = 1, n_modes
    eig_val(m) = REAL(EigenVar % EigenValues(m), KIND=dp)
    omega(m)   = SQRT(MAX(0.0_dp, eig_val(m)))
    freq_hz(m) = omega(m) / TWO_PI
  END DO

  ! --- 2. Extract Eigenvectors Directly from EigenVar ---
  DO m = 1, n_modes
    DO n = 1, n_nodes
      p_idx = n
      IF (ASSOCIATED(EigenVar % Perm)) THEN
        p_idx = EigenVar % Perm(n)
      END IF
      IF (p_idx <= 0) CYCLE

      DO c = 1, MIN(3, ndofs_per_node)
        row_u = ndofs_per_node * (p_idx - 1) + c
        IF (row_u >= 1 .AND. row_u <= SIZE(EigenVar % EigenVectors, 2)) THEN
          u_modes(c, n, m) = REAL(EigenVar % EigenVectors(m, row_u), KIND=dp)
        END IF
      END DO

      IF (is_6dof) THEN
        DO c = 1, 3
          row_th = 6 * (p_idx - 1) + 3 + c
          IF (row_th >= 1 .AND. row_th <= SIZE(EigenVar % EigenVectors, 2)) THEN
            theta_modes(c, n, m) = REAL(EigenVar % EigenVectors(m, row_th), KIND=dp)
          END IF
        END DO
      END IF
    END DO
  END DO

  ! --- 3. Determine Mass Matrix Source (Direct MassValues vs Beam Fallback) ---
  has_nonzero_mass = .FALSE.
  IF (ASSOCIATED(A)) THEN
    IF (ASSOCIATED(A % MassValues)) THEN
      IF (ANY(ABS(A % MassValues) > 1.0e-30_dp)) has_nonzero_mass = .TRUE.
    END IF
  END IF

  ALLOCATE(lumped_mass(6, n_nodes))
  lumped_mass = 0.0_dp

  IF (has_nonzero_mass) THEN
    CALL Info('responsespectra', 'Using in-memory Elmer Matrix % MassValues (StressSolve / ShellSolver)')
    DO n = 1, n_nodes
      p_idx = n
      IF (ASSOCIATED(EigenVar % Perm)) p_idx = EigenVar % Perm(n)
      IF (p_idx <= 0) CYCLE
      DO d = 1, MIN(6, ndofs_per_node)
        i = ndofs_per_node * (p_idx - 1) + d
        DO j = A % Rows(i), A % Rows(i+1) - 1
          col = A % Cols(j)
          IF (MOD(col - 1, ndofs_per_node) + 1 == d) THEN
            lumped_mass(d, n) = lumped_mass(d, n) + A % MassValues(j)
          END IF
        END DO
      END DO
    END DO
  ELSE
    CALL Info('responsespectra', 'MassValues empty (BeamSolver3D); assembling consistent beam mass in memory')
    ALLOCATE(M_beam(n_dofs, n_dofs))
    M_beam = 0.0_dp

    n_elems = Model % Mesh % NumberOfBulkElements
    DO elem_id = 1, n_elems
      Element => Model % Elements(elem_id)
      IF (Element % TYPE % ElementCode /= 202) CYCLE

      NodeIndexes => Element % NodeIndexes
      x1 = [Model % Mesh % Nodes % x(NodeIndexes(1)), &
            Model % Mesh % Nodes % y(NodeIndexes(1)), &
            Model % Mesh % Nodes % z(NodeIndexes(1))]
      x2 = [Model % Mesh % Nodes % x(NodeIndexes(2)), &
            Model % Mesh % Nodes % y(NodeIndexes(2)), &
            Model % Mesh % Nodes % z(NodeIndexes(2))]

      dx = x2 - x1
      L  = SQRT(SUM(dx**2))
      IF (L <= 0.0_dp) CYCLE
      e1 = dx / L

      Material => GetMaterial(Element)
      rho  = GetConstReal(Material, 'Density', Found)
      area = GetConstReal(Material, 'Cross Section Area', Found)
      i2   = GetConstReal(Material, 'Second Moment of Area 2', Found)
      i3   = GetConstReal(Material, 'Second Moment of Area 3', Found)
      jx   = i2 + i3

      dir = [0.0_dp, 0.0_dp, 1.0_dp]
      NULLIFY(DirPtr)
      CALL GetConstRealArray(Material, DirPtr, 'Director', Found)
      IF (Found .AND. ASSOCIATED(DirPtr)) THEN
        IF (SIZE(DirPtr, 1) >= 3) dir = DirPtr(1:3, 1)
      END IF

      e2 = [dir(2)*e1(3) - dir(3)*e1(2), &
            dir(3)*e1(1) - dir(1)*e1(3), &
            dir(1)*e1(2) - dir(2)*e1(1)]
      IF (SQRT(SUM(e2**2)) < 1.0e-12_dp) THEN
        dir = [0.0_dp, 1.0_dp, 0.0_dp]
        e2 = [dir(2)*e1(3) - dir(3)*e1(2), &
              dir(3)*e1(1) - dir(1)*e1(3), &
              dir(1)*e1(2) - dir(2)*e1(1)]
      END IF
      e2 = e2 / SQRT(SUM(e2**2))
      e3 = [e1(2)*e2(3) - e1(3)*e2(2), &
            e1(3)*e2(1) - e1(1)*e2(3), &
            e1(1)*e2(2) - e1(2)*e2(1)]

      T(1,:) = e1; T(2,:) = e2; T(3,:) = e3

      m_loc = 0.0_dp
      c_fac = rho * area * L / 6.0_dp
      m_loc(1,1) = 2.0_dp * c_fac; m_loc(1,7) = 1.0_dp * c_fac
      m_loc(7,1) = 1.0_dp * c_fac; m_loc(7,7) = 2.0_dp * c_fac

      c_fac = rho * jx * L / 6.0_dp
      m_loc(4,4)  = 2.0_dp * c_fac; m_loc(4,10)  = 1.0_dp * c_fac
      m_loc(10,4) = 1.0_dp * c_fac; m_loc(10,10) = 2.0_dp * c_fac

      c_fac = rho * area * L / 420.0_dp
      m_loc(2,2)   =  156.0_dp * c_fac;  m_loc(2,6)   =  22.0_dp * L * c_fac
      m_loc(2,8)   =   54.0_dp * c_fac;  m_loc(2,12)  = -13.0_dp * L * c_fac
      m_loc(6,2)   =   22.0_dp * L * c_fac; m_loc(6,6) =   4.0_dp * L**2 * c_fac
      m_loc(6,8)   =   13.0_dp * L * c_fac; m_loc(6,12)=  -3.0_dp * L**2 * c_fac
      m_loc(8,2)   =   54.0_dp * c_fac;  m_loc(8,6)   =  13.0_dp * L * c_fac
      m_loc(8,8)   =  156.0_dp * c_fac;  m_loc(8,12)  = -22.0_dp * L * c_fac
      m_loc(12,2)  =  -13.0_dp * L * c_fac; m_loc(12,6)=  -3.0_dp * L**2 * c_fac
      m_loc(12,8)  =  -22.0_dp * L * c_fac; m_loc(12,12)=  4.0_dp * L**2 * c_fac

      m_loc(3,3)   =  156.0_dp * c_fac;  m_loc(3,5)   = -22.0_dp * L * c_fac
      m_loc(3,9)   =   54.0_dp * c_fac;  m_loc(3,11)  =  13.0_dp * L * c_fac
      m_loc(5,3)   =  -22.0_dp * L * c_fac; m_loc(5,5) =   4.0_dp * L**2 * c_fac
      m_loc(5,9)   =  -13.0_dp * L * c_fac; m_loc(5,11)=  -3.0_dp * L**2 * c_fac
      m_loc(9,3)   =   54.0_dp * c_fac;  m_loc(9,5)   = -13.0_dp * L * c_fac
      m_loc(9,9)   =  156.0_dp * c_fac;  m_loc(9,11)  =  22.0_dp * L * c_fac
      m_loc(11,3)  =   13.0_dp * L * c_fac; m_loc(11,5)=  -3.0_dp * L**2 * c_fac
      m_loc(11,9)  =   22.0_dp * L * c_fac; m_loc(11,11)=  4.0_dp * L**2 * c_fac

      R_mat = 0.0_dp
      R_mat(1:3, 1:3) = T; R_mat(4:6, 4:6) = T
      R_mat(7:9, 7:9) = T; R_mat(10:12, 10:12) = T
      m_glob = MATMUL(TRANSPOSE(R_mat), MATMUL(m_loc, R_mat))

      DO a_idx = 1, 2
        DO i = 1, 6
          gi = 6 * (NodeIndexes(a_idx) - 1) + i
          DO b_idx = 1, 2
            DO j = 1, 6
              gj = 6 * (NodeIndexes(b_idx) - 1) + j
              M_beam(gi, gj) = M_beam(gi, gj) + m_glob(6*(a_idx-1)+i, 6*(b_idx-1)+j)
            END DO
          END DO
        END DO
      END DO
    END DO

    DO n = 1, n_nodes
      DO d = 1, 6
        gi = 6 * (n - 1) + d
        DO j = 1, n_nodes
          gj = 6 * (j - 1) + d
          lumped_mass(d, n) = lumped_mass(d, n) + M_beam(gi, gj)
        END DO
      END DO
    END DO
  END IF

  total_mass_xyz(1) = SUM(lumped_mass(1, :))
  total_mass_xyz(2) = SUM(lumped_mass(2, :))
  total_mass_xyz(3) = SUM(lumped_mass(3, :))

  ! --- 4. Rigid-Body Influence Vectors (6 DOFs: X, Y, Z, RX, RY, RZ) ---
  ALLOCATE(phi_vec(n_dofs), m_phi_vec(n_dofs), r_vec(n_dofs, 6))
  r_vec = 0.0_dp
  DO n = 1, n_nodes
    r_vec(6*(n-1) + 1, 1) = 1.0_dp
    r_vec(6*(n-1) + 2, 2) = 1.0_dp
    r_vec(6*(n-1) + 3, 3) = 1.0_dp

    r_vec(6*(n-1) + 2, 4) = -Model % Mesh % Nodes % z(n)
    r_vec(6*(n-1) + 3, 4) =  Model % Mesh % Nodes % y(n)
    r_vec(6*(n-1) + 4, 4) =  1.0_dp

    r_vec(6*(n-1) + 1, 5) =  Model % Mesh % Nodes % z(n)
    r_vec(6*(n-1) + 3, 5) = -Model % Mesh % Nodes % x(n)
    r_vec(6*(n-1) + 5, 5) =  1.0_dp

    r_vec(6*(n-1) + 1, 6) = -Model % Mesh % Nodes % y(n)
    r_vec(6*(n-1) + 2, 6) =  Model % Mesh % Nodes % x(n)
    r_vec(6*(n-1) + 6, 6) =  1.0_dp
  END DO

  IF (n_primary_nodes <= 0) n_primary_nodes = n_nodes
  n_out_nodes = MIN(n_primary_nodes, n_nodes)

  ALLOCATE(pf(6, n_modes), em(6, n_modes))
  ALLOCATE(modal_u(3, n_nodes, n_modes, 3), nrl_disp(3, n_nodes, 3))
  pf = 0.0_dp; em = 0.0_dp; tot_em = 0.0_dp
  modal_u = 0.0_dp; nrl_disp = 0.0_dp

  IF (use_custom_spectrum) THEN
    d_start = shock_dir
    d_end   = shock_dir
  ELSE
    d_start = 1
    d_end   = 3
  END IF

  ! --- 5. Modal Participation Factors, Effective Masses & Spectral Scaling ---
  DO m = 1, n_modes
    max_u = MAXVAL(ABS(u_modes(:,:,m)))
    IF (max_u > 0.0_dp) THEN
      u_modes(:,:,m)     = u_modes(:,:,m) / max_u
      theta_modes(:,:,m) = theta_modes(:,:,m) / max_u
    END IF

    DO n = 1, n_nodes
      phi_vec(6*(n-1) + 1) = u_modes(1, n, m)
      phi_vec(6*(n-1) + 2) = u_modes(2, n, m)
      phi_vec(6*(n-1) + 3) = u_modes(3, n, m)
      phi_vec(6*(n-1) + 4) = theta_modes(1, n, m)
      phi_vec(6*(n-1) + 5) = theta_modes(2, n, m)
      phi_vec(6*(n-1) + 6) = theta_modes(3, n, m)
    END DO

    m_phi_vec = 0.0_dp
    IF (has_nonzero_mass) THEN
      CALL matvec_elmer_csr(A, EigenVar % Perm, ndofs_per_node, n_nodes, phi_vec, m_phi_vec)
    ELSE
      m_phi_vec = MATMUL(M_beam, phi_vec)
    END IF

    gen_mass = DOT_PRODUCT(phi_vec, m_phi_vec)
    DO d = 1, 6
      L_dof(d) = DOT_PRODUCT(m_phi_vec, r_vec(:, d))
    END DO

    IF (gen_mass > 1.0e-20_dp) THEN
      DO d = 1, 6
        pf(d, m) = L_dof(d) / gen_mass
        em(d, m) = (L_dof(d)**2) / gen_mass
      END DO
    END IF
    tot_em = tot_em + em(:, m)

    DO d = d_start, d_end
      IF (use_custom_spectrum) THEN
        sa_g = interpolate_spectrum(freq_hz(m), spec_freq, spec_sa, interp_type)
        da   = sa_g * spectrum_scale
      ELSE
        w_kips = (em(d, m) * mass_to_lbf) / 1000.0_dp
        a0 = acca * ((accb + w_kips) / (accc + w_kips)) + accd
        v0 = vela * ((velb + w_kips) / (velc + w_kips))
        aa = acc_dir(d) * a0
        va = vel_dir(d) * v0
        da = MIN(aa * g_accel, va * omega(m))
        IF (da < min_da) da = min_da
      END IF

      IF (omega(m) > 1.0e-12_dp) THEN
        DO n = 1, n_nodes
          modal_u(:, n, m, d) = pf(d, m) * (da / (omega(m)**2)) * u_modes(:, n, m)
        END DO
      END IF
    END DO
  END DO

  IF (ALLOCATED(M_beam)) DEALLOCATE(M_beam)

  ! --- 6. Modal Combination (SRSS or NRL 1396) ---
  DO d = d_start, d_end
    DO n = 1, n_nodes
      DO c = 1, 3
        IF (use_custom_spectrum .AND. TRIM(ADJUSTL(comb_method)) == 'SRSS') THEN
          nrl_disp(c, n, d) = srss_combine(modal_u(c, n, 1:n_modes, d))
        ELSE
          nrl_disp(c, n, d) = nrl_combine(modal_u(c, n, 1:n_modes, d))
        END IF
      END DO
    END DO
  END DO

  ! --- 7. Write Summary (.dat) & Export Variables to Elmer Mesh for VTU ---
  CALL write_ccx_dat(TRIM(dat_file), n_modes, n_out_nodes, print_eigenvectors, print_nrl_dat, &
                     use_custom_spectrum, shock_dir, comb_method, &
                     eig_val, omega, freq_hz, pf, em, tot_em, u_modes, theta_modes, nrl_disp)

  CALL export_to_elmer_vtu(Model, Solver, n_nodes, use_custom_spectrum, shock_dir, nrl_disp)

  WRITE(Message, '(A, 3ES13.5)') 'Active Structural Mass (X, Y, Z)       : ', &
      total_mass_xyz(1), total_mass_xyz(2), total_mass_xyz(3)
  CALL Info('responsespectra', Message)
  WRITE(Message, '(A, 3ES13.5)') 'Captured Effective Modal Mass (X, Y, Z): ', &
      tot_em(1), tot_em(2), tot_em(3)
  CALL Info('responsespectra', Message)
  WRITE(Message, '(A, A)')       'Wrote summary report to                : ', TRIM(dat_file)
  CALL Info('responsespectra', Message)

CONTAINS

  SUBROUTINE matvec_elmer_csr(Mat, Perm, ndof_node, n_pts, x_6dof, y_6dof)
    TYPE(Matrix_t), POINTER, INTENT(IN) :: Mat
    INTEGER, POINTER, INTENT(IN) :: Perm(:)
    INTEGER, INTENT(IN) :: ndof_node, n_pts
    REAL(KIND=dp), INTENT(IN) :: x_6dof(:)
    REAL(KIND=dp), INTENT(OUT) :: y_6dof(:)

    INTEGER :: n_i, p_i, d_i, r_csr, j_csr, c_csr, p_c, d_c, n_c
    INTEGER, ALLOCATABLE :: inv_perm(:)

    ALLOCATE(inv_perm(SIZE(Perm)))
    inv_perm = 0
    DO n_i = 1, n_pts
      IF (Perm(n_i) > 0 .AND. Perm(n_i) <= SIZE(inv_perm)) inv_perm(Perm(n_i)) = n_i
    END DO

    y_6dof = 0.0_dp
    DO n_i = 1, n_pts
      p_i = Perm(n_i)
      IF (p_i <= 0) CYCLE
      DO d_i = 1, MIN(6, ndof_node)
        r_csr = ndof_node * (p_i - 1) + d_i
        DO j_csr = Mat % Rows(r_csr), Mat % Rows(r_csr + 1) - 1
          c_csr = Mat % Cols(j_csr)
          p_c   = (c_csr - 1) / ndof_node + 1
          d_c   = MOD(c_csr - 1, ndof_node) + 1
          IF (p_c >= 1 .AND. p_c <= SIZE(inv_perm) .AND. d_c <= 6) THEN
            n_c = inv_perm(p_c)
            IF (n_c > 0) THEN
              y_6dof(6*(n_i-1) + d_i) = y_6dof(6*(n_i-1) + d_i) + &
                                        Mat % MassValues(j_csr) * x_6dof(6*(n_c-1) + d_c)
            END IF
          END IF
        END DO
      END DO
    END DO
    DEALLOCATE(inv_perm)
  END SUBROUTINE matvec_elmer_csr

  SUBROUTINE export_to_elmer_vtu(Mod, Slv, n_pts, use_cust, s_dir, disp_arr)
    TYPE(Model_t) :: Mod
    TYPE(Solver_t) :: Slv
    INTEGER, INTENT(IN) :: n_pts, s_dir
    LOGICAL, INTENT(IN) :: use_cust
    REAL(KIND=dp), INTENT(IN) :: disp_arr(:,:,:)

    INTEGER :: d, d_s, d_e, n, c, p_idx
    CHARACTER(LEN=32) :: vec_names(3), mag_names(3)
    REAL(KIND=dp), POINTER :: vec_vals(:), mag_vals(:)
    INTEGER, POINTER :: new_perm(:)
    TYPE(Variable_t), POINTER :: Var

    IF (use_cust) THEN
      vec_names = [CHARACTER(LEN=32) :: 'Custom_Disp_Shock_X', 'Custom_Disp_Shock_Y', 'Custom_Disp_Shock_Z']
      mag_names = [CHARACTER(LEN=32) :: 'Custom_Mag_Shock_X',  'Custom_Mag_Shock_Y',  'Custom_Mag_Shock_Z']
      d_s = s_dir; d_e = s_dir
    ELSE
      vec_names = [CHARACTER(LEN=32) :: 'NRL_Disp_Shock_X', 'NRL_Disp_Shock_Y', 'NRL_Disp_Shock_Z']
      mag_names = [CHARACTER(LEN=32) :: 'NRL_Mag_Shock_X',  'NRL_Mag_Shock_Y',  'NRL_Mag_Shock_Z']
      d_s = 1; d_e = 3
    END IF

    DO d = d_s, d_e
      Var => VariableGet(Mod % Mesh % Variables, TRIM(vec_names(d)))
      IF (.NOT. ASSOCIATED(Var)) THEN
        ALLOCATE(vec_vals(3 * n_pts), new_perm(n_pts))
        DO n = 1, n_pts; new_perm(n) = n; END DO
        CALL VariableAddVector(Mod % Mesh % Variables, Mod % Mesh, Slv, &
                               TRIM(vec_names(d)), 3, vec_vals, new_perm, Output=.TRUE.)
        Var => VariableGet(Mod % Mesh % Variables, TRIM(vec_names(d)))
      END IF
      DO n = 1, n_pts
        p_idx = Var % Perm(n)
        IF (p_idx > 0) THEN
          DO c = 1, 3
            Var % Values(3*(p_idx-1) + c) = disp_arr(c, n, d)
          END DO
        END IF
      END DO

      Var => VariableGet(Mod % Mesh % Variables, TRIM(mag_names(d)))
      IF (.NOT. ASSOCIATED(Var)) THEN
        ALLOCATE(mag_vals(n_pts), new_perm(n_pts))
        DO n = 1, n_pts; new_perm(n) = n; END DO
        CALL VariableAdd(Mod % Mesh % Variables, Mod % Mesh, Slv, &
                         TRIM(mag_names(d)), 1, mag_vals, new_perm, Output=.TRUE.)
        Var => VariableGet(Mod % Mesh % Variables, TRIM(mag_names(d)))
      END IF
      DO n = 1, n_pts
        p_idx = Var % Perm(n)
        IF (p_idx > 0) THEN
          Var % Values(p_idx) = SQRT(SUM(disp_arr(:, n, d)**2))
        END IF
      END DO
    END DO
  END SUBROUTINE export_to_elmer_vtu

  PURE REAL(KIND=dp) FUNCTION srss_combine(vals)
    REAL(KIND=dp), INTENT(IN) :: vals(:)
    srss_combine = SQRT(SUM(vals**2))
  END FUNCTION srss_combine

  PURE REAL(KIND=dp) FUNCTION nrl_combine(vals)
    REAL(KIND=dp), INTENT(IN) :: vals(:)
    INTEGER :: idx, idx_max
    REAL(KIND=dp) :: max_v, sum_sq
    max_v = 0.0_dp; idx_max = 1
    DO idx = 1, SIZE(vals)
      IF (ABS(vals(idx)) > max_v) THEN
        max_v = ABS(vals(idx)); idx_max = idx
      END IF
    END DO
    sum_sq = 0.0_dp
    DO idx = 1, SIZE(vals)
      IF (idx /= idx_max) sum_sq = sum_sq + vals(idx)**2
    END DO
    nrl_combine = max_v + SQRT(sum_sq)
  END FUNCTION nrl_combine

  REAL(KIND=dp) FUNCTION interpolate_spectrum(f_target, f_arr, sa_arr, mode_str)
    REAL(KIND=dp), INTENT(IN) :: f_target, f_arr(:), sa_arr(:)
    CHARACTER(LEN=*), INTENT(IN) :: mode_str
    INTEGER :: n_pts, idx
    REAL(KIND=dp) :: f1, f2, s1, s2, t, lf, lf1, lf2, ls1, ls2

    n_pts = SIZE(f_arr)
    IF (n_pts == 1 .OR. f_target <= f_arr(1)) THEN
      interpolate_spectrum = sa_arr(1); RETURN
    END IF
    IF (f_target >= f_arr(n_pts)) THEN
      interpolate_spectrum = sa_arr(n_pts); RETURN
    END IF

    DO idx = 1, n_pts - 1
      IF (f_target >= f_arr(idx) .AND. f_target <= f_arr(idx+1)) THEN
        f1 = f_arr(idx); f2 = f_arr(idx+1)
        s1 = sa_arr(idx); s2 = sa_arr(idx+1)
        IF (ABS(f2 - f1) < 1.0e-15_dp) THEN
          interpolate_spectrum = s1; RETURN
        END IF
        IF (TRIM(ADJUSTL(mode_str)) == 'loglog' .AND. f1 > 0.0_dp .AND. f2 > 0.0_dp .AND. &
            s1 > 0.0_dp .AND. s2 > 0.0_dp) THEN
          lf = LOG10(f_target); lf1 = LOG10(f1); lf2 = LOG10(f2)
          ls1 = LOG10(s1); ls2 = LOG10(s2)
          t = (lf - lf1) / (lf2 - lf1)
          interpolate_spectrum = 10.0_dp**(ls1 + t * (ls2 - ls1))
        ELSE
          t = (f_target - f1) / (f2 - f1)
          interpolate_spectrum = s1 + t * (s2 - s1)
        END IF
        RETURN
      END IF
    END DO
    interpolate_spectrum = sa_arr(n_pts)
  END FUNCTION interpolate_spectrum

  SUBROUTINE read_spectrum_file(fname, n_pts, f_arr, sa_arr)
    CHARACTER(LEN=*), INTENT(IN) :: fname
    INTEGER, INTENT(OUT) :: n_pts
    REAL(KIND=dp), ALLOCATABLE, INTENT(OUT) :: f_arr(:), sa_arr(:)
    INTEGER :: u, ios, cnt, idx1, idx2
    REAL(KIND=dp) :: f_val, sa_val, tmp_f, tmp_sa
    CHARACTER(LEN=512) :: line
    LOGICAL :: file_exists

    INQUIRE(FILE=TRIM(fname), EXIST=file_exists)
    IF (.NOT. file_exists) CALL Fatal('responsespectra', 'Spectrum file not found: ' // TRIM(fname))

    OPEN(NEWUNIT=u, FILE=TRIM(fname), STATUS='OLD', ACTION='READ', IOSTAT=ios)
    IF (ios /= 0) CALL Fatal('responsespectra', 'Error opening spectrum file: ' // TRIM(fname))

    cnt = 0
    DO
      READ(u, '(A)', IOSTAT=ios) line
      IF (ios /= 0) EXIT
      line = ADJUSTL(line)
      IF (LEN_TRIM(line) == 0) CYCLE
      IF (line(1:1) == '!' .OR. line(1:1) == '#' .OR. line(1:1) == '%') CYCLE
      READ(line, *, IOSTAT=ios) f_val, sa_val
      IF (ios == 0) cnt = cnt + 1
    END DO
    IF (cnt == 0) CALL Fatal('responsespectra', 'No valid (Frequency, Sa) pairs in spectrum file')

    n_pts = cnt
    ALLOCATE(f_arr(n_pts), sa_arr(n_pts))
    REWIND(u)
    cnt = 0
    DO
      READ(u, '(A)', IOSTAT=ios) line
      IF (ios /= 0) EXIT
      line = ADJUSTL(line)
      IF (LEN_TRIM(line) == 0) CYCLE
      IF (line(1:1) == '!' .OR. line(1:1) == '#' .OR. line(1:1) == '%') CYCLE
      READ(line, *, IOSTAT=ios) f_val, sa_val
      IF (ios == 0) THEN
        cnt = cnt + 1; f_arr(cnt) = f_val; sa_arr(cnt) = sa_val
      END IF
    END DO
    CLOSE(u)

    DO idx1 = 1, n_pts - 1
      DO idx2 = idx1 + 1, n_pts
        IF (f_arr(idx2) < f_arr(idx1)) THEN
          tmp_f = f_arr(idx1); f_arr(idx1) = f_arr(idx2); f_arr(idx2) = tmp_f
          tmp_sa = sa_arr(idx1); sa_arr(idx1) = sa_arr(idx2); sa_arr(idx2) = tmp_sa
        END IF
      END DO
    END DO
  END SUBROUTINE read_spectrum_file

  SUBROUTINE write_ccx_dat(fname, n_m, n_out, prt_eig, prt_nrl, &
                           use_cust, s_dir, c_meth, &
                           ev, om, fhz, pf_all, em_all, tem_all, u_m, th_m, nrl_d)
    CHARACTER(LEN=*), INTENT(IN) :: fname, c_meth
    INTEGER, INTENT(IN) :: n_m, n_out, s_dir
    LOGICAL, INTENT(IN) :: prt_eig, prt_nrl, use_cust
    REAL(KIND=dp), INTENT(IN) :: ev(:), om(:), fhz(:)
    REAL(KIND=dp), INTENT(IN) :: pf_all(:,:), em_all(:,:), tem_all(6)
    REAL(KIND=dp), INTENT(IN) :: u_m(:,:,:), th_m(:,:,:), nrl_d(:,:,:)
    INTEGER :: u, mode_i, node_i, dir_i, d_s, d_e
    REAL(KIND=dp) :: mag
    CHARACTER(LEN=1) :: dir_labels(3)

    dir_labels = ['X', 'Y', 'Z']
    OPEN(NEWUNIT=u, FILE=TRIM(fname), STATUS='REPLACE', ACTION='WRITE')
    WRITE(u, '(A)') ''
    WRITE(u, '(A)') '     E I G E N V A L U E   O U T P U T'
    WRITE(u, '(A)') ''
    WRITE(u, '(A)') ' MODE NO    EIGENVALUE                       FREQUENCY'
    WRITE(u, '(A)') '                                    REAL PART        IMAGINARY PART'
    WRITE(u, '(A)') '                               (RAD/TIME) (CYCLES/TIME) (RAD/TIME)'
    WRITE(u, '(A)') ''
    DO mode_i = 1, n_m
      WRITE(u, '(I8, 4X, E14.7, 2X, E14.7, 2X, E14.7, 2X, E14.7)') &
          mode_i, ev(mode_i), om(mode_i), fhz(mode_i), 0.0_dp
    END DO

    WRITE(u, '(A)') ''
    WRITE(u, '(A)') '     P A R T I C I P A T I O N   F A C T O R S'
    WRITE(u, '(A)') ''
    WRITE(u, '(A)') ' MODE NO        X              Y              Z              RX             RY             RZ'
    WRITE(u, '(A)') ''
    DO mode_i = 1, n_m
      WRITE(u, '(I8, 6(1X, E14.7))') &
          mode_i, pf_all(1,mode_i), pf_all(2,mode_i), pf_all(3,mode_i), &
                  pf_all(4,mode_i), pf_all(5,mode_i), pf_all(6,mode_i)
    END DO

    WRITE(u, '(A)') ''
    WRITE(u, '(A)') '     E F F E C T I V E   M O D A L   M A S S'
    WRITE(u, '(A)') ''
    WRITE(u, '(A)') ' MODE NO        X              Y              Z              RX             RY             RZ'
    WRITE(u, '(A)') ''
    DO mode_i = 1, n_m
      WRITE(u, '(I8, 6(1X, E14.7))') &
          mode_i, em_all(1,mode_i), em_all(2,mode_i), em_all(3,mode_i), &
                  em_all(4,mode_i), em_all(5,mode_i), em_all(6,mode_i)
    END DO
    WRITE(u, '(A8, 6(1X, E14.7))') &
        ' TOTAL  ', tem_all(1), tem_all(2), tem_all(3), tem_all(4), tem_all(5), tem_all(6)

    IF (prt_eig) THEN
      DO mode_i = 1, n_m
        WRITE(u, '(A)') ''
        WRITE(u, '(A, E14.7)') ' displacements (vx,vy,vz) for set NALL and time ', fhz(mode_i)
        WRITE(u, '(A)') ''
        DO node_i = 1, n_out
          WRITE(u, '(I10, 3(2X, E13.6))') node_i, u_m(1,node_i,mode_i), u_m(2,node_i,mode_i), u_m(3,node_i,mode_i)
        END DO
        WRITE(u, '(A)') ''
        WRITE(u, '(A, E14.7)') ' rotations (rx,ry,rz) for set NALL and time ', fhz(mode_i)
        WRITE(u, '(A)') ''
        DO node_i = 1, n_out
          WRITE(u, '(I10, 3(2X, E13.6))') node_i, th_m(1,node_i,mode_i), th_m(2,node_i,mode_i), th_m(3,node_i,mode_i)
        END DO
      END DO
    END IF

    IF (prt_nrl) THEN
      WRITE(u, '(A)') ''
      IF (use_cust) THEN
        WRITE(u, '(A, A, A)') '     C U S T O M   S P E C T R U M   D I S P L A C E M E N T S   (', &
                              TRIM(ADJUSTL(c_meth)), ')'
        d_s = s_dir; d_e = s_dir
      ELSE
        WRITE(u, '(A)') '     N R L   1 3 9 6   S H O C K   D I S P L A C E M E N T S'
        d_s = 1; d_e = 3
      END IF

      DO dir_i = d_s, d_e
        WRITE(u, '(A)') ''
        WRITE(u, '(A, A)') ' displacements (vx,vy,vz,mag) for set NALL and excitation direction ', dir_labels(dir_i)
        WRITE(u, '(A)') '    NODE         VX             VY             VZ             MAG'
        WRITE(u, '(A)') ''
        DO node_i = 1, n_out
          mag = SQRT(nrl_d(1,node_i,dir_i)**2 + nrl_d(2,node_i,dir_i)**2 + nrl_d(3,node_i,dir_i)**2)
          WRITE(u, '(I10, 4(2X, E13.6))') node_i, nrl_d(1,node_i,dir_i), nrl_d(2,node_i,dir_i), nrl_d(3,node_i,dir_i), mag
        END DO
      END DO
    END IF
    CLOSE(u)
  END SUBROUTINE write_ccx_dat

END SUBROUTINE responsespectra