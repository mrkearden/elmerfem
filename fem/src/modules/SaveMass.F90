SUBROUTINE SaveMass(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  TYPE(Matrix_t), POINTER :: A
  TYPE(Element_t), POINTER :: Element
  TYPE(ValueList_t), POINTER :: Material
  INTEGER, POINTER :: NodeIndexes(:)
  REAL(KIND=dp), POINTER :: DirPtr(:,:)
  INTEGER :: s, i, j, col, count, elem_id, n_elems, n_nodes, ndofs, a_idx, b_idx, gi, gj
  REAL(KIND=dp) :: val, rho, area, i2, i3, jx, L, c
  REAL(KIND=dp) :: x1(3), x2(3), dx(3), e1(3), e2(3), e3(3), dir(3), T(3,3)
  REAL(KIND=dp) :: m_loc(12,12), m_glob(12,12), R_mat(12,12)
  REAL(KIND=dp), ALLOCATABLE :: M_full(:,:)
  LOGICAL :: found_matrix, has_nonzero, Found

  found_matrix = .FALSE.
  has_nonzero  = .FALSE.
  NULLIFY(A)

  ! 1. Search for a solver with MassValues populated (StressSolve, ShellSolver)
  DO s = 1, Model % NumberOfSolvers
    IF (ASSOCIATED(Model % Solvers(s) % Matrix)) THEN
      IF (ASSOCIATED(Model % Solvers(s) % Matrix % MassValues)) THEN
        A => Model % Solvers(s) % Matrix
        found_matrix = .TRUE.
        IF (ANY(ABS(A % MassValues) > 1.0e-30_dp)) THEN
          has_nonzero = .TRUE.
          EXIT
        END IF
      END IF
    END IF
  END DO

  ! Case A: Standard Elmer solver already assembled MassValues (StressSolve / ShellSolver)
  IF (found_matrix .AND. has_nonzero) THEN
    OPEN(UNIT=50, FILE='mass_matrix.dat', STATUS='REPLACE')
    count = 0
    DO i = 1, A % NumberOfRows
      DO j = A % Rows(i), A % Rows(i+1) - 1
        col = A % Cols(j)
        val = A % MassValues(j)
        IF (ABS(val) > 1.0e-30_dp) THEN
          WRITE(50, '(I10, I10, ES25.16)') i, col, val
          count = count + 1
        END IF
      END DO
    END DO
    CLOSE(50)

    WRITE(Message, '(A, I0, A)') 'Exported ', count, ' non-zero entries from Solver MassValues to mass_matrix.dat'
    CALL Info('SaveMass', Message)
    RETURN
  END IF

  ! Case B: BeamSolver3D fallback (MassValues is zero -> assemble consistent 6-DOF beam mass)
  n_nodes = Model % Mesh % NumberOfNodes
  ndofs   = 6 * n_nodes
  ALLOCATE(M_full(ndofs, ndofs))
  M_full = 0.0_dp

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

    ! Read Director(3) from Material if provided, otherwise default to [0, 0, 1]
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

    T(1,:) = e1
    T(2,:) = e2
    T(3,:) = e3

    m_loc = 0.0_dp
    ! Axial (u1)
    c = rho * area * L / 6.0_dp
    m_loc(1,1) = 2.0_dp * c; m_loc(1,7) = 1.0_dp * c
    m_loc(7,1) = 1.0_dp * c; m_loc(7,7) = 2.0_dp * c

    ! Torsion (theta1)
    c = rho * jx * L / 6.0_dp
    m_loc(4,4)  = 2.0_dp * c; m_loc(4,10)  = 1.0_dp * c
    m_loc(10,4) = 1.0_dp * c; m_loc(10,10) = 2.0_dp * c

    ! Bending 1-2 plane (u2, theta3)
    c = rho * area * L / 420.0_dp
    m_loc(2,2)   =  156.0_dp * c;  m_loc(2,6)   =  22.0_dp * L * c
    m_loc(2,8)   =   54.0_dp * c;  m_loc(2,12)  = -13.0_dp * L * c
    m_loc(6,2)   =   22.0_dp * L * c; m_loc(6,6) =   4.0_dp * L**2 * c
    m_loc(6,8)   =   13.0_dp * L * c; m_loc(6,12)=  -3.0_dp * L**2 * c
    m_loc(8,2)   =   54.0_dp * c;  m_loc(8,6)   =  13.0_dp * L * c
    m_loc(8,8)   =  156.0_dp * c;  m_loc(8,12)  = -22.0_dp * L * c
    m_loc(12,2)  =  -13.0_dp * L * c; m_loc(12,6)=  -3.0_dp * L**2 * c
    m_loc(12,8)  =  -22.0_dp * L * c; m_loc(12,12)=  4.0_dp * L**2 * c

    ! Bending 1-3 plane (u3, theta2)
    m_loc(3,3)   =  156.0_dp * c;  m_loc(3,5)   = -22.0_dp * L * c
    m_loc(3,9)   =   54.0_dp * c;  m_loc(3,11)  =  13.0_dp * L * c
    m_loc(5,3)   =  -22.0_dp * L * c; m_loc(5,5) =   4.0_dp * L**2 * c
    m_loc(5,9)   =  -13.0_dp * L * c; m_loc(5,11)=  -3.0_dp * L**2 * c
    m_loc(9,3)   =   54.0_dp * c;  m_loc(9,5)   = -13.0_dp * L * c
    m_loc(9,9)   =  156.0_dp * c;  m_loc(9,11)  =  22.0_dp * L * c
    m_loc(11,3)  =   13.0_dp * L * c; m_loc(11,5)=  -3.0_dp * L**2 * c
    m_loc(11,9)  =   22.0_dp * L * c; m_loc(11,11)=  4.0_dp * L**2 * c

    R_mat = 0.0_dp
    R_mat(1:3,   1:3)   = T
    R_mat(4:6,   4:6)   = T
    R_mat(7:9,   7:9)   = T
    R_mat(10:12, 10:12) = T

    m_glob = MATMUL(TRANSPOSE(R_mat), MATMUL(m_loc, R_mat))

    DO a_idx = 1, 2
      DO i = 1, 6
        gi = 6 * (NodeIndexes(a_idx) - 1) + i
        DO b_idx = 1, 2
          DO j = 1, 6
            gj = 6 * (NodeIndexes(b_idx) - 1) + j
            M_full(gi, gj) = M_full(gi, gj) + m_glob(6*(a_idx-1)+i, 6*(b_idx-1)+j)
          END DO
        END DO
      END DO
    END DO
  END DO

  OPEN(UNIT=50, FILE='mass_matrix.dat', STATUS='REPLACE')
  count = 0
  DO i = 1, ndofs
    DO j = 1, ndofs
      IF (ABS(M_full(i, j)) > 1.0e-30_dp) THEN
        WRITE(50, '(I10, I10, ES25.16)') i, j, M_full(i, j)
        count = count + 1
      END IF
    END DO
  END DO
  CLOSE(50)
  DEALLOCATE(M_full)

  IF (count == 0) THEN
    CALL Fatal('SaveMass', 'MassValues was empty and no 202 beam elements were found!')
  END IF

  WRITE(Message, '(A, I0, A)') 'Assembled and wrote ', count, ' non-zero beam mass entries to mass_matrix.dat'
  CALL Info('SaveMass', Message)
END SUBROUTINE SaveMass