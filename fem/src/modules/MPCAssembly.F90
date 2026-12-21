! ==============================================================================
! MPCAssembly.F90 - Complete Elmer Solver for Abaqus *EQUATION / Nastran MPCs
! Compatible with StressSolve, ElasticSolve, BeamSolver3D, and ShellSolver.
! Supports Steady-State, Transient, Nonlinear, and Eigenvalue (Modal) Analyses.
! Handles single-equation RBE3 and multi-equation 6-DOF RBE2 orphan pilot nodes
! (Perm(node) == 0) via exact algebraic Schur-complement condensation
! (zero dummy elements, zero matrix row resizing, full MUMPS/ARPACK stability).
! ==============================================================================
MODULE MPCAssemblyHelpers
  USE DefUtils
  IMPLICIT NONE

  TYPE OrphanEq_t
    INTEGER :: num_terms = 0
    REAL(KIND=dp) :: rhs = 0.0_dp
    INTEGER, ALLOCATABLE :: nodes(:), dofs(:)
    REAL(KIND=dp), ALLOCATABLE :: coeffs(:)
  END TYPE OrphanEq_t

CONTAINS

  SUBROUTINE SolveSmallLinearSystem(N, A_in, B_in, X_out)
    INTEGER, INTENT(IN) :: N
    REAL(KIND=dp), INTENT(IN) :: A_in(N, N), B_in(N)
    REAL(KIND=dp), INTENT(OUT) :: X_out(N)
    REAL(KIND=dp) :: M(N, N), rhs(N), factor, pivot, tmp
    INTEGER :: i, j, k, max_row

    M = A_in
    rhs = B_in

    DO k = 1, N - 1
      max_row = k
      pivot = ABS(M(k, k))
      DO i = k + 1, N
        IF (ABS(M(i, k)) > pivot) THEN
          pivot = ABS(M(i, k))
          max_row = i
        END IF
      END DO

      IF (max_row /= k) THEN
        DO j = k, N
          tmp = M(k, j)
          M(k, j) = M(max_row, j)
          M(max_row, j) = tmp
        END DO
        tmp = rhs(k)
        rhs(k) = rhs(max_row)
        rhs(max_row) = tmp
      END IF

      IF (ABS(M(k, k)) < 1.0d-30) THEN
        CALL Fatal('MPCAssembler', 'Singular Cm^T*Cm matrix in orphan MPC condensation.')
      END IF

      DO i = k + 1, N
        factor = M(i, k) / M(k, k)
        DO j = k + 1, N
          M(i, j) = M(i, j) - factor * M(k, j)
        END DO
        rhs(i) = rhs(i) - factor * rhs(k)
      END DO
    END DO

    IF (ABS(M(N, N)) < 1.0d-30) THEN
      CALL Fatal('MPCAssembler', 'Singular Cm^T*Cm matrix in orphan MPC condensation.')
    END IF

    X_out(N) = rhs(N) / M(N, N)
    DO i = N - 1, 1, -1
      tmp = rhs(i)
      DO j = i + 1, N
        tmp = tmp - M(i, j) * X_out(j)
      END DO
      X_out(i) = tmp / M(i, i)
    END DO
  END SUBROUTINE SolveSmallLinearSystem


  SUBROUTINE BuildOrphanOperators(num_oeq, oeqs, Perm, DOFs, &
       n_m, m_nodes, m_dofs, n_s, s_rows, Cs, Cm, P_mat, rhs_d)
    INTEGER, INTENT(IN) :: num_oeq, DOFs
    TYPE(OrphanEq_t), INTENT(IN) :: oeqs(num_oeq)
    INTEGER, INTENT(IN) :: Perm(:)
    INTEGER, INTENT(OUT) :: n_m, n_s
    INTEGER, ALLOCATABLE, INTENT(OUT) :: m_nodes(:), m_dofs(:), s_rows(:)
    REAL(KIND=dp), ALLOCATABLE, INTENT(OUT) :: Cs(:,:), Cm(:,:), P_mat(:,:), rhs_d(:)

    INTEGER :: k, i, j, row_id, nd, df
    INTEGER, ALLOCATABLE :: tmp_mn(:), tmp_md(:), tmp_sr(:)
    REAL(KIND=dp), ALLOCATABLE :: CtC(:,:), CtCm_col(:), sol_col(:)
    LOGICAL :: exists

    ALLOCATE(tmp_mn(num_oeq * 6), tmp_md(num_oeq * 6), tmp_sr(num_oeq * 12))
    n_m = 0
    n_s = 0

    DO k = 1, num_oeq
      DO i = 1, oeqs(k) % num_terms
        nd = oeqs(k) % nodes(i)
        df = oeqs(k) % dofs(i)
        IF (nd >= 1 .AND. nd <= SIZE(Perm)) THEN
          IF (Perm(nd) <= 0) THEN
            exists = .FALSE.
            DO j = 1, n_m
              IF (tmp_mn(j) == nd .AND. tmp_md(j) == df) THEN
                exists = .TRUE.
                EXIT
              END IF
            END DO
            IF (.NOT. exists) THEN
              n_m = n_m + 1
              tmp_mn(n_m) = nd
              tmp_md(n_m) = df
            END IF
          ELSE
            row_id = DOFs * (Perm(nd) - 1) + df
            exists = .FALSE.
            DO j = 1, n_s
              IF (tmp_sr(j) == row_id) THEN
                exists = .TRUE.
                EXIT
              END IF
            END DO
            IF (.NOT. exists) THEN
              n_s = n_s + 1
              tmp_sr(n_s) = row_id
            END IF
          END IF
        END IF
      END DO
    END DO

    ALLOCATE(m_nodes(n_m), m_dofs(n_m), s_rows(n_s))
    m_nodes = tmp_mn(1:n_m)
    m_dofs  = tmp_md(1:n_m)
    s_rows  = tmp_sr(1:n_s)
    DEALLOCATE(tmp_mn, tmp_md, tmp_sr)

    ALLOCATE(Cs(num_oeq, n_s), Cm(num_oeq, n_m), P_mat(num_oeq, n_m), rhs_d(num_oeq))
    Cs = 0.0_dp
    Cm = 0.0_dp
    P_mat = 0.0_dp

    DO k = 1, num_oeq
      rhs_d(k) = oeqs(k) % rhs
      DO i = 1, oeqs(k) % num_terms
        nd = oeqs(k) % nodes(i)
        df = oeqs(k) % dofs(i)
        IF (nd >= 1 .AND. nd <= SIZE(Perm)) THEN
          IF (Perm(nd) <= 0) THEN
            DO j = 1, n_m
              IF (m_nodes(j) == nd .AND. m_dofs(j) == df) THEN
                Cm(k, j) = Cm(k, j) + oeqs(k) % coeffs(i)
                EXIT
              END IF
            END DO
          ELSE
            row_id = DOFs * (Perm(nd) - 1) + df
            DO j = 1, n_s
              IF (s_rows(j) == row_id) THEN
                Cs(k, j) = Cs(k, j) + oeqs(k) % coeffs(i)
                EXIT
              END IF
            END DO
          END IF
        END IF
      END DO
    END DO

    ! Compute P_mat = Cm * (Cm^T * Cm)^(-1)
    ALLOCATE(CtC(n_m, n_m), CtCm_col(n_m), sol_col(n_m))
    CtC = MATMUL(TRANSPOSE(Cm), Cm)
    DO k = 1, num_oeq
      CtCm_col = Cm(k, :)
      CALL SolveSmallLinearSystem(n_m, CtC, CtCm_col, sol_col)
      P_mat(k, :) = sol_col
    END DO
    DEALLOCATE(CtC, CtCm_col, sol_col)
  END SUBROUTINE BuildOrphanOperators


  SUBROUTINE ConvertListToCRS(A)
    TYPE(Matrix_t), POINTER :: A
    IF (.NOT. ASSOCIATED(A)) RETURN
    IF (A % Format /= MATRIX_LIST) RETURN
    CALL List_toCRSMatrix(A)
    CALL CRS_SortMatrix(A)
  END SUBROUTINE ConvertListToCRS


  SUBROUTINE AddToCRSMass(A, row_i, col_j, m_ij)
    TYPE(Matrix_t), POINTER :: A
    INTEGER, INTENT(IN) :: row_i, col_j
    REAL(KIND=dp), INTENT(IN) :: m_ij
    INTEGER :: p
    IF (.NOT. ASSOCIATED(A % MassValues)) RETURN
    DO p = A % Rows(row_i), A % Rows(row_i + 1) - 1
      IF (A % Cols(p) == col_j) THEN
        A % MassValues(p) = A % MassValues(p) + m_ij
        RETURN
      END IF
    END DO
  END SUBROUTINE AddToCRSMass

END MODULE MPCAssemblyHelpers


SUBROUTINE MPCAssembler(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  USE MPCAssemblyHelpers
  IMPLICIT NONE

  TYPE(Model_t), TARGET :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  TYPE(Solver_t), POINTER :: TargetSolver
  TYPE(Variable_t), POINTER :: Var
  TYPE(Matrix_t), POINTER :: A
  INTEGER, POINTER :: Perm(:)
  INTEGER :: DOFs, i, j, k, num_eq, num_terms, ios, target_id
  INTEGER :: row_i, col_j, n_active, load_node, mass_node, num_oeq, n_m, n_s
  REAL(KIND=dp) :: rhs_val, penalty, max_diag, k_ij, f_i, m_ij, norm, schur_val
  LOGICAL :: Found, FileExists, has_orphan_mass, DoSolve, has_orphan_term
  REAL(KIND=dp), POINTER :: load_vec(:,:), mass_vec(:,:)

  INTEGER, ALLOCATABLE :: eq_nodes(:), eq_dofs(:)
  REAL(KIND=dp), ALLOCATABLE :: eq_coeffs(:)
  TYPE(OrphanEq_t), ALLOCATABLE :: oeqs(:)
  INTEGER, ALLOCATABLE :: m_nodes(:), m_dofs(:), s_rows(:)
  REAL(KIND=dp), ALLOCATABLE :: Cs(:,:), Cm(:,:), P_mat(:,:), rhs_d(:)
  REAL(KIND=dp), ALLOCATABLE :: K_schur(:,:), f_m(:), m_m(:), eff_d(:), f_s(:), M_s(:,:)
  CHARACTER(LEN=256) :: mpc_file

  target_id = ListGetInteger(Solver % Values, 'Target Solver', Found)
  IF (Found .AND. target_id >= 1 .AND. target_id <= Model % NumberOfSolvers) THEN
    TargetSolver => Model % Solvers(target_id)
  ELSE
    TargetSolver => Solver
  END IF

  Var => TargetSolver % Variable
  IF (.NOT. ASSOCIATED(Var)) CALL Fatal('MPCAssembler', 'Target Solver has no Variable.')
  A => TargetSolver % Matrix
  IF (.NOT. ASSOCIATED(A)) CALL Fatal('MPCAssembler', 'Target Solver has no Matrix.')

  Perm => Var % Perm
  DOFs = Var % DOFs

  mpc_file = ListGetString(Solver % Values, 'MPC File', Found)
  IF (.NOT. Found) mpc_file = ListGetString(TargetSolver % Values, 'MPC File', Found)
  IF (.NOT. Found) mpc_file = 'mpc.inp'

  INQUIRE(FILE=TRIM(mpc_file), EXIST=FileExists)
  IF (.NOT. FileExists) THEN
    CALL Fatal('MPCAssembler', 'MPC input file not found: ' // TRIM(mpc_file))
  END IF

  load_node = ListGetInteger(Solver % Values, 'MPC Load Node', Found)
  IF (.NOT. Found) load_node = ListGetInteger(TargetSolver % Values, 'MPC Load Node', Found)
  IF (.NOT. Found) load_node = -1

  load_vec => ListGetConstRealArray(Solver % Values, 'MPC Load Vector', Found)
  IF (.NOT. Found) load_vec => ListGetConstRealArray(TargetSolver % Values, 'MPC Load Vector', Found)
  IF (.NOT. Found) NULLIFY(load_vec)

  mass_node = ListGetInteger(Solver % Values, 'MPC Mass Node', Found)
  IF (.NOT. Found) mass_node = ListGetInteger(TargetSolver % Values, 'MPC Mass Node', Found)
  IF (.NOT. Found) mass_node = -1

  mass_vec => ListGetConstRealArray(Solver % Values, 'MPC Mass Vector', Found)
  IF (.NOT. Found) mass_vec => ListGetConstRealArray(TargetSolver % Values, 'MPC Mass Vector', Found)
  IF (.NOT. Found) NULLIFY(mass_vec)

  has_orphan_mass = (mass_node > 0 .AND. ASSOCIATED(mass_vec))

  IF (ASSOCIATED(A % BulkValues)) THEN
    IF (SIZE(A % BulkValues) == SIZE(A % Values)) THEN
      IF (MAXVAL(ABS(A % BulkValues)) > 0.0_dp) THEN
        A % Values = A % BulkValues
      END IF
    END IF
  END IF

  max_diag = 0.0_dp
  DO i = 1, A % NumberOfRows
    IF (A % Diag(i) > 0) THEN
      max_diag = MAX(max_diag, ABS(A % Values(A % Diag(i))))
    END IF
  END DO
  IF (max_diag <= 0.0_dp) max_diag = 1.0d6

  penalty = ListGetConstReal(Solver % Values, 'MPC Penalty Factor', Found)
  IF (.NOT. Found) penalty = ListGetConstReal(TargetSolver % Values, 'MPC Penalty Factor', Found)
  IF (.NOT. Found) penalty = 1.0d5
  penalty = penalty * max_diag

  OPEN(UNIT=77, FILE=TRIM(mpc_file), STATUS='OLD', ACTION='READ', IOSTAT=ios)
  IF (ios /= 0) CALL Fatal('MPCAssembler', 'Failed to open MPC file: ' // TRIM(mpc_file))

  READ(77, *, IOSTAT=ios) num_eq
  IF (ios /= 0) THEN
    CLOSE(77)
    CALL Fatal('MPCAssembler', 'Error reading number of MPC equations.')
  END IF

  ALLOCATE(oeqs(num_eq))
  num_oeq = 0

  DO k = 1, num_eq
    READ(77, *, IOSTAT=ios) num_terms, rhs_val
    IF (ios /= 0) EXIT

    ALLOCATE(eq_nodes(num_terms), eq_dofs(num_terms), eq_coeffs(num_terms))
    has_orphan_term = .FALSE.
    n_active = 0
    DO i = 1, num_terms
      READ(77, *, IOSTAT=ios) eq_nodes(i), eq_dofs(i), eq_coeffs(i)
      IF (eq_dofs(i) < 1 .OR. eq_dofs(i) > DOFs) THEN
        CALL Fatal('MPCAssembler', 'MPC DOF index exceeds solver DOFs.')
      END IF
      IF (eq_nodes(i) >= 1 .AND. eq_nodes(i) <= SIZE(Perm)) THEN
        IF (Perm(eq_nodes(i)) > 0) THEN
          n_active = n_active + 1
        ELSE
          has_orphan_term = .TRUE.
        END IF
      END IF
    END DO

    IF (has_orphan_term) THEN
      num_oeq = num_oeq + 1
      oeqs(num_oeq) % num_terms = num_terms
      oeqs(num_oeq) % rhs = rhs_val
      ALLOCATE(oeqs(num_oeq) % nodes(num_terms), oeqs(num_oeq) % dofs(num_terms), oeqs(num_oeq) % coeffs(num_terms))
      oeqs(num_oeq) % nodes  = eq_nodes
      oeqs(num_oeq) % dofs   = eq_dofs
      oeqs(num_oeq) % coeffs = eq_coeffs
    ELSE IF (n_active >= 2) THEN
      DO i = 1, num_terms
        IF (Perm(eq_nodes(i)) <= 0) CYCLE
        row_i = DOFs * (Perm(eq_nodes(i)) - 1) + eq_dofs(i)
        f_i = penalty * rhs_val * eq_coeffs(i)
        A % RHS(row_i) = A % RHS(row_i) + f_i

        DO j = 1, num_terms
          IF (Perm(eq_nodes(j)) <= 0) CYCLE
          col_j = DOFs * (Perm(eq_nodes(j)) - 1) + eq_dofs(j)
          k_ij = penalty * eq_coeffs(i) * eq_coeffs(j)
          CALL AddToMatrixElement(A, row_i, col_j, k_ij)
        END DO
      END DO
    END IF

    DEALLOCATE(eq_nodes, eq_dofs, eq_coeffs)
  END DO
  CLOSE(77)

  ! Exact Schur-complement condensation for all orphan-node equations (RBE3 & 6-DOF RBE2)
  IF (num_oeq > 0) THEN
    CALL BuildOrphanOperators(num_oeq, oeqs(1:num_oeq), Perm, DOFs, &
         n_m, m_nodes, m_dofs, n_s, s_rows, Cs, Cm, P_mat, rhs_d)

    ALLOCATE(K_schur(n_s, n_s), f_m(n_m), eff_d(num_oeq), f_s(n_s))
    K_schur = penalty * (MATMUL(TRANSPOSE(Cs), Cs) - &
              MATMUL(TRANSPOSE(Cs), MATMUL(P_mat, MATMUL(TRANSPOSE(Cm), Cs))))

    f_m = 0.0_dp
    IF (load_node > 0 .AND. ASSOCIATED(load_vec)) THEN
      DO j = 1, n_m
        IF (m_nodes(j) == load_node .AND. m_dofs(j) <= SIZE(load_vec, 1)) THEN
          f_m(j) = load_vec(m_dofs(j), 1)
        END IF
      END DO
    END IF

    eff_d = rhs_d - MATMUL(P_mat, f_m)
    f_s = MATMUL(TRANSPOSE(Cs), penalty * eff_d - &
          MATMUL(P_mat, MATMUL(TRANSPOSE(Cm), penalty * eff_d))) - &
          MATMUL(TRANSPOSE(Cs), MATMUL(P_mat, f_m))

    DO i = 1, n_s
      A % RHS(s_rows(i)) = A % RHS(s_rows(i)) + f_s(i)
      DO j = 1, n_s
        schur_val = K_schur(i, j)
        IF (ABS(schur_val) > 0.0_dp .OR. has_orphan_mass) THEN
          CALL AddToMatrixElement(A, s_rows(i), s_rows(j), schur_val)
        END IF
      END DO
    END DO

    DEALLOCATE(K_schur, f_m, eff_d, f_s)
  END IF

  CALL ConvertListToCRS(A)

  ! Condense orphan pilot node lumped mass into CRS MassValues via M_s = (P*Cs)^T * M_m * (P*Cs)
  IF (num_oeq > 0 .AND. has_orphan_mass) THEN
    IF (.NOT. ASSOCIATED(A % MassValues)) THEN
      ALLOCATE(A % MassValues(SIZE(A % Values)))
      A % MassValues = 0.0_dp
    END IF

    ALLOCATE(m_m(n_m), M_s(n_s, n_s))
    m_m = 0.0_dp
    DO j = 1, n_m
      IF (m_nodes(j) == mass_node .AND. m_dofs(j) <= SIZE(mass_vec, 1)) THEN
        m_m(j) = mass_vec(m_dofs(j), 1)
      END IF
    END DO

    M_s = 0.0_dp
    DO k = 1, n_m
      IF (ABS(m_m(k)) > 0.0_dp) THEN
        DO i = 1, n_s
          DO j = 1, n_s
            M_s(i, j) = M_s(i, j) + m_m(k) * &
                 DOT_PRODUCT(P_mat(:, k), Cs(:, i)) * DOT_PRODUCT(P_mat(:, k), Cs(:, j))
          END DO
        END DO
      END IF
    END DO

    DO i = 1, n_s
      DO j = 1, n_s
        m_ij = M_s(i, j)
        IF (ABS(m_ij) > 0.0_dp) THEN
          CALL AddToCRSMass(A, s_rows(i), s_rows(j), m_ij)
        END IF
      END DO
    END DO

    DEALLOCATE(m_m, M_s)
  END IF

  IF (num_oeq > 0) THEN
    DEALLOCATE(m_nodes, m_dofs, s_rows, Cs, Cm, P_mat, rhs_d)
  END IF
  DO k = 1, num_oeq
    DEALLOCATE(oeqs(k) % nodes, oeqs(k) % dofs, oeqs(k) % coeffs)
  END DO
  DEALLOCATE(oeqs)

  CALL Info('MPCAssembler', 'Injected MPC equations and rebuilt CRS matrix.', Level=5)

  DoSolve = ListGetLogical(Solver % Values, 'Solve Target System', Found)
  IF (.NOT. Found) DoSolve = .FALSE.
  IF (DoSolve) THEN
    Solver % Matrix => TargetSolver % Matrix
    Solver % Variable => TargetSolver % Variable
    norm = DefaultSolve()
  END IF
END SUBROUTINE MPCAssembler


SUBROUTINE MPCRecover(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  USE MPCAssemblyHelpers
  IMPLICIT NONE

  TYPE(Model_t), TARGET :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  TYPE(Solver_t), POINTER :: ParentSolver
  TYPE(Variable_t), POINTER :: Var
  INTEGER, POINTER :: Perm(:)
  INTEGER :: DOFs, i, k, num_eq, num_terms, ios, target_id, num_oeq, n_m, n_s
  REAL(KIND=dp) :: rhs_val
  LOGICAL :: Found, FileExists, has_orphan_term
  INTEGER, ALLOCATABLE :: eq_nodes(:), eq_dofs(:)
  REAL(KIND=dp), ALLOCATABLE :: eq_coeffs(:)
  TYPE(OrphanEq_t), ALLOCATABLE :: oeqs(:)
  INTEGER, ALLOCATABLE :: m_nodes(:), m_dofs(:), s_rows(:)
  REAL(KIND=dp), ALLOCATABLE :: Cs(:,:), Cm(:,:), P_mat(:,:), rhs_d(:), u_s(:), u_m(:)
  CHARACTER(LEN=256) :: mpc_file

  target_id = ListGetInteger(Solver % Values, 'Target Solver', Found)
  IF (.NOT. Found) target_id = 1
  ParentSolver => Model % Solvers(target_id)
  Var => ParentSolver % Variable
  IF (.NOT. ASSOCIATED(Var)) RETURN

  Perm => Var % Perm
  DOFs = Var % DOFs

  mpc_file = ListGetString(ParentSolver % Values, 'MPC File', Found)
  IF (.NOT. Found) mpc_file = ListGetString(Solver % Values, 'MPC File', Found)
  IF (.NOT. Found) mpc_file = 'mpc.inp'
  INQUIRE(FILE=TRIM(mpc_file), EXIST=FileExists)
  IF (.NOT. FileExists) RETURN

  OPEN(UNIT=77, FILE=TRIM(mpc_file), STATUS='OLD', ACTION='READ', IOSTAT=ios)
  READ(77, *, IOSTAT=ios) num_eq
  ALLOCATE(oeqs(num_eq))
  num_oeq = 0

  DO k = 1, num_eq
    READ(77, *, IOSTAT=ios) num_terms, rhs_val
    ALLOCATE(eq_nodes(num_terms), eq_dofs(num_terms), eq_coeffs(num_terms))
    has_orphan_term = .FALSE.
    DO i = 1, num_terms
      READ(77, *, IOSTAT=ios) eq_nodes(i), eq_dofs(i), eq_coeffs(i)
      IF (eq_nodes(i) >= 1 .AND. eq_nodes(i) <= SIZE(Perm)) THEN
        IF (Perm(eq_nodes(i)) <= 0) has_orphan_term = .TRUE.
      END IF
    END DO

    IF (has_orphan_term) THEN
      num_oeq = num_oeq + 1
      oeqs(num_oeq) % num_terms = num_terms
      oeqs(num_oeq) % rhs = rhs_val
      ALLOCATE(oeqs(num_oeq) % nodes(num_terms), oeqs(num_oeq) % dofs(num_terms), oeqs(num_oeq) % coeffs(num_terms))
      oeqs(num_oeq) % nodes  = eq_nodes
      oeqs(num_oeq) % dofs   = eq_dofs
      oeqs(num_oeq) % coeffs = eq_coeffs
    END IF
    DEALLOCATE(eq_nodes, eq_dofs, eq_coeffs)
  END DO
  CLOSE(77)

  IF (num_oeq > 0) THEN
    CALL BuildOrphanOperators(num_oeq, oeqs(1:num_oeq), Perm, DOFs, &
         n_m, m_nodes, m_dofs, n_s, s_rows, Cs, Cm, P_mat, rhs_d)

    ALLOCATE(u_s(n_s), u_m(n_m))
    DO i = 1, n_s
      u_s(i) = Var % Values(s_rows(i))
    END DO

    ! Least-squares 6-DOF recovery: u_m = (Cm^T * Cm)^(-1) * Cm^T * (rhs_d - Cs * u_s)
    u_m = MATMUL(TRANSPOSE(P_mat), rhs_d - MATMUL(Cs, u_s))

    DO i = 1, n_m
      WRITE(*,'(A,I6,A,I2,A,ES14.6)') 'MPCRecover: Node ', m_nodes(i), &
           ' DOF ', m_dofs(i), ' = ', u_m(i)
    END DO

    DEALLOCATE(m_nodes, m_dofs, s_rows, Cs, Cm, P_mat, rhs_d, u_s, u_m)
  END IF

  DO k = 1, num_oeq
    DEALLOCATE(oeqs(k) % nodes, oeqs(k) % dofs, oeqs(k) % coeffs)
  END DO
  DEALLOCATE(oeqs)
END SUBROUTINE MPCRecover
