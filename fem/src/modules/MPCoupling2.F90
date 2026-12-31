!------------------------------------------------------------------------------
! MPCoupling.F90
! Custom Elmer FEM User Solver for Reference-Node-to-Boundary Couplings
! Zero dummy elements required: builds A % ConstraintMatrix directly in CRS.
! Supports:
!   - Kinematic Coupling (1 row per slave node per DOF)
!   - Distributing Coupling (1 weighted-sum row per DOF across boundary)
!   - Pivot (solid elements): the boundary turns as a unit about a fixed axis
!     parallel to y through (Pivot X, Pivot Z), for any rotation angle. The
!     motion of one boundary node, the Reference Node, drives all others.
!     Fix Displacement 2 = 0 on the same boundary. The radial scale of the
!     end section is left to the structure's own stiffness.
!------------------------------------------------------------------------------
SUBROUTINE MPCoupling( Model, Solver, dt, TransientSimulation )
  USE DefUtils
  IMPLICIT NONE

  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  ! Local variables
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Matrix_t), POINTER :: A, CMat
  TYPE(ValueList_t), POINTER :: Params, BC
  TYPE(Element_t), POINTER :: Elem
  TYPE(Nodes_t) :: ElemNodes
  TYPE(GaussIntegrationPoints_t) :: IP
  TYPE(Variable_t), POINTER :: DispVar

  INTEGER, POINTER :: Perm(:)
  INTEGER :: i, j, k, n, t, d, dofs, nNodes, nUnique, RefNode, RefIdx
  INTEGER :: dofStart, dofEnd, nElemNodes, istat
  INTEGER :: TotalConstraintRows, TotalNonZeros, CurRow, CurNZ
  INTEGER, ALLOCATABLE :: NodeMask(:), UniqueNodes(:)

  REAL(KIND=dp), ALLOCATABLE :: Weights(:), NodalArea(:)
  REAL(KIND=dp) :: TotalWeight, detJ, u, v, w, s
  REAL(KIND=dp) :: rx, ry, rz, xref, yref, zref
  REAL(KIND=dp) :: Basis(27), dBasisdx(27,3)

  REAL(KIND=dp) :: xp, zp, am, bm, pn, qn, lam, mu, dd
  CHARACTER(LEN=MAX_NAME_LEN) :: CouplingType, VarName
  LOGICAL :: Found, GotIt, UseAreaWeight, IncludeRot

  !----------------------------------------------------------------------------
  ! 1. Initialize Mesh, Target Variable, and Primary System Matrix
  !----------------------------------------------------------------------------
  Mesh => Solver % Mesh
  IF ( .NOT. ASSOCIATED(Mesh) ) CALL Fatal('MPCoupling', 'No mesh associated with solver.')

  Params => GetSolverParams()
  VarName = GetString( Params, 'Target Variable', Found )
  IF ( .NOT. Found ) VarName = 'Displacement'

  DispVar => VariableGet( Mesh % Variables, TRIM(VarName) )
  IF ( .NOT. ASSOCIATED(DispVar) ) THEN
    CALL Fatal('MPCoupling', 'Target Variable not found: ' // TRIM(VarName))
  END IF

  Perm => DispVar % Perm
  dofs = DispVar % DOFs

  A => Solver % Matrix
  IF ( .NOT. ASSOCIATED(A) ) THEN
    DO i = 1, Model % NumberOfSolvers
      IF ( ASSOCIATED(Model % Solvers(i) % Variable, DispVar) ) THEN
        A => Model % Solvers(i) % Matrix
        EXIT
      END IF
    END DO
  END IF

  IF ( .NOT. ASSOCIATED(A) ) THEN
    CALL Fatal('MPCoupling', 'Could not locate system matrix for ' // TRIM(VarName))
  END IF

  nNodes = Mesh % NumberOfNodes
  ALLOCATE( NodeMask(nNodes), NodalArea(nNodes), STAT=istat )
  IF ( istat /= 0 ) CALL Fatal('MPCoupling', 'Memory allocation failed.')

  !----------------------------------------------------------------------------
  ! PASS 1: Count Total Constraint Rows & Non-Zeros for Exact CRS Allocation
  !----------------------------------------------------------------------------
  TotalConstraintRows = 0
  TotalNonZeros = 0

  DO t = 1, Model % NumberOfBCs
    BC => Model % BCs(t) % Values
    CouplingType = GetString( BC, 'Coupling Type', Found )
    IF ( .NOT. Found ) CYCLE

    RefNode = GetInteger( BC, 'Reference Node', GotIt )
    IF ( .NOT. GotIt ) CALL Fatal('MPCoupling', 'Coupling BC missing "Reference Node".')
    IF ( RefNode < 1 .OR. RefNode > nNodes ) CALL Fatal('MPCoupling', 'Reference Node out of bounds.')
    IF ( Perm(RefNode) <= 0 ) CALL Fatal('MPCoupling', 'Reference Node has inactive Perm.')

    dofStart = GetInteger( BC, 'Coupling DOF Start', GotIt )
    IF ( .NOT. GotIt ) dofStart = 1
    dofEnd = GetInteger( BC, 'Coupling DOF End', GotIt )
    IF ( .NOT. GotIt ) dofEnd = MIN(3, dofs)

    IncludeRot = GetLogical( BC, 'Include Rotation', GotIt )
    IF ( .NOT. GotIt ) IncludeRot = .FALSE.

    NodeMask = 0
    nUnique = 0
    DO i = 1, Mesh % NumberOfBoundaryElements
      Elem => GetBoundaryElement(i)
      IF ( .NOT. ASSOCIATED(Elem) ) CYCLE
      IF ( Elem % BoundaryInfo % Constraint /= Model % BCs(t) % Tag ) CYCLE

      DO k = 1, GetElementNOFNodes(Elem)
        n = Elem % NodeIndexes(k)
        IF ( n == RefNode .OR. Perm(n) <= 0 ) CYCLE
        IF ( NodeMask(n) == 0 ) THEN
          nUnique = nUnique + 1
          NodeMask(n) = nUnique
        END IF
      END DO
    END DO

    IF ( nUnique == 0 ) CYCLE

    SELECT CASE ( TRIM(CouplingType) )
    CASE ( 'Kinematic', 'kinematic', 'KINEMATIC' )
      DO d = dofStart, dofEnd
        TotalConstraintRows = TotalConstraintRows + nUnique
        IF ( IncludeRot .AND. dofs >= 6 .AND. d <= 3 ) THEN
          TotalNonZeros = TotalNonZeros + 4 * nUnique
        ELSE
          TotalNonZeros = TotalNonZeros + 2 * nUnique
        END IF
      END DO

    CASE ( 'Pivot', 'pivot', 'PIVOT' )
      TotalConstraintRows = TotalConstraintRows + 2 * nUnique
      TotalNonZeros = TotalNonZeros + 6 * nUnique

    CASE ( 'Distributing', 'distributing', 'DISTRIBUTING' )
      DO d = dofStart, dofEnd
        TotalConstraintRows = TotalConstraintRows + 1
        TotalNonZeros = TotalNonZeros + (nUnique + 1)
      END DO

    CASE DEFAULT
      CALL Fatal('MPCoupling', 'Unknown Coupling Type: ' // TRIM(CouplingType))
    END SELECT
  END DO

  IF ( TotalConstraintRows == 0 ) THEN
    DEALLOCATE( NodeMask, NodalArea )
    RETURN
  END IF

  !----------------------------------------------------------------------------
  ! Allocate / Reset A % ConstraintMatrix in Native CRS Format
  !----------------------------------------------------------------------------
  IF ( ASSOCIATED(A % ConstraintMatrix) ) THEN
    CALL FreeMatrix( A % ConstraintMatrix )
    NULLIFY( A % ConstraintMatrix )
  END IF

  CMat => AllocateMatrix()
  CMat % Format = MATRIX_CRS
  CMat % Ordered = .FALSE.
  CMat % NumberOfRows = TotalConstraintRows
  CMat % Subband = 0
  CMat % Symmetric = .FALSE.

  ALLOCATE( CMat % Rows(TotalConstraintRows + 1), &
            CMat % Cols(TotalNonZeros), &
            CMat % Values(TotalNonZeros), &
            CMat % RHS(TotalConstraintRows), STAT=istat )
  IF ( istat /= 0 ) CALL Fatal('MPCoupling', 'Failed to allocate ConstraintMatrix CRS arrays.')

  CMat % Rows = 0
  CMat % Cols = 0
  CMat % Values = 0.0d0
  CMat % RHS = 0.0d0
  CMat % Rows(1) = 1

  !----------------------------------------------------------------------------
  ! PASS 2: Populate ConstraintMatrix CRS Rows and Values
  !----------------------------------------------------------------------------
  CurRow = 0
  CurNZ  = 0

  DO t = 1, Model % NumberOfBCs
    BC => Model % BCs(t) % Values
    CouplingType = GetString( BC, 'Coupling Type', Found )
    IF ( .NOT. Found ) CYCLE

    RefNode = GetInteger( BC, 'Reference Node', GotIt )
    RefIdx  = Perm(RefNode)

    dofStart = GetInteger( BC, 'Coupling DOF Start', GotIt )
    IF ( .NOT. GotIt ) dofStart = 1
    dofEnd = GetInteger( BC, 'Coupling DOF End', GotIt )
    IF ( .NOT. GotIt ) dofEnd = MIN(3, dofs)

    UseAreaWeight = GetLogical( BC, 'Area Weighted', GotIt )
    IF ( .NOT. GotIt ) UseAreaWeight = .TRUE.

    IncludeRot = GetLogical( BC, 'Include Rotation', GotIt )
    IF ( .NOT. GotIt ) IncludeRot = .FALSE.

    NodeMask = 0
    NodalArea = 0.0d0
    nUnique = 0

    DO i = 1, Mesh % NumberOfBoundaryElements
      Elem => GetBoundaryElement(i)
      IF ( .NOT. ASSOCIATED(Elem) ) CYCLE
      IF ( Elem % BoundaryInfo % Constraint /= Model % BCs(t) % Tag ) CYCLE

      nElemNodes = GetElementNOFNodes(Elem)
      CALL GetElementNodes( ElemNodes, Elem )

      IP = GaussPoints(Elem)
      DO j = 1, IP % n
        u = IP % u(j); v = IP % v(j); w = IP % w(j)
        GotIt = ElementInfo( Elem, ElemNodes, u, v, w, detJ, Basis, dBasisdx )
        s = IP % s(j) * detJ
        DO k = 1, nElemNodes
          n = Elem % NodeIndexes(k)
          NodalArea(n) = NodalArea(n) + Basis(k) * s
        END DO
      END DO

      DO k = 1, nElemNodes
        n = Elem % NodeIndexes(k)
        IF ( n == RefNode .OR. Perm(n) <= 0 ) CYCLE
        IF ( NodeMask(n) == 0 ) THEN
          nUnique = nUnique + 1
          NodeMask(n) = nUnique
        END IF
      END DO
    END DO

    IF ( nUnique == 0 ) CYCLE

    ALLOCATE( UniqueNodes(nUnique), Weights(nUnique), STAT=istat )
    DO n = 1, nNodes
      IF ( NodeMask(n) > 0 ) UniqueNodes(NodeMask(n)) = n
    END DO

    TotalWeight = 0.0d0
    DO i = 1, nUnique
      n = UniqueNodes(i)
      IF ( UseAreaWeight .AND. NodalArea(n) > 0.0d0 ) THEN
        Weights(i) = NodalArea(n)
      ELSE
        Weights(i) = 1.0d0
      END IF
      TotalWeight = TotalWeight + Weights(i)
    END DO
    Weights = Weights / TotalWeight

    xref = Mesh % Nodes % x(RefNode)
    yref = Mesh % Nodes % y(RefNode)
    zref = Mesh % Nodes % z(RefNode)

    SELECT CASE ( TRIM(CouplingType) )

    CASE ( 'Kinematic', 'kinematic', 'KINEMATIC' )
      DO d = dofStart, dofEnd
        DO i = 1, nUnique
          n = UniqueNodes(i)
          CurRow = CurRow + 1

          rx = Mesh % Nodes % x(n) - xref
          ry = Mesh % Nodes % y(n) - yref
          rz = Mesh % Nodes % z(n) - zref

          ! Slave node DOF: +1.0
          CurNZ = CurNZ + 1
          CMat % Cols(CurNZ)   = dofs * (Perm(n) - 1) + d
          CMat % Values(CurNZ) = 1.0d0

          ! Reference node translational DOF: -1.0
          CurNZ = CurNZ + 1
          CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + d
          CMat % Values(CurNZ) = -1.0d0

          ! Optional 6-DOF rigid-body rotational arms
          IF ( IncludeRot .AND. dofs >= 6 .AND. d <= 3 ) THEN
            IF ( d == 1 ) THEN
              CurNZ = CurNZ + 1
              CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + 5
              CMat % Values(CurNZ) = -rz
              CurNZ = CurNZ + 1
              CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + 6
              CMat % Values(CurNZ) = ry
            ELSE IF ( d == 2 ) THEN
              CurNZ = CurNZ + 1
              CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + 4
              CMat % Values(CurNZ) = rz
              CurNZ = CurNZ + 1
              CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + 6
              CMat % Values(CurNZ) = -rx
            ELSE IF ( d == 3 ) THEN
              CurNZ = CurNZ + 1
              CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + 4
              CMat % Values(CurNZ) = -ry
              CurNZ = CurNZ + 1
              CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + 5
              CMat % Values(CurNZ) = rx
            END IF
          END IF

          CMat % Rows(CurRow + 1) = CurNZ + 1
        END DO
      END DO

    CASE ( 'Pivot', 'pivot', 'PIVOT' )
      xp = GetConstReal( BC, 'Pivot X', GotIt )
      IF ( .NOT. GotIt ) CALL Fatal('MPCoupling', 'Pivot needs "Pivot X".')
      zp = GetConstReal( BC, 'Pivot Z', GotIt )
      IF ( .NOT. GotIt ) CALL Fatal('MPCoupling', 'Pivot needs "Pivot Z".')
      am = xref - xp
      bm = zref - zp
      dd = am*am + bm*bm
      IF ( dd <= 0.0_dp ) CALL Fatal('MPCoupling', 'Reference Node lies on the pivot axis.')

      DO i = 1, nUnique
        n = UniqueNodes(i)
        pn = Mesh % Nodes % x(n) - xp
        qn = Mesh % Nodes % z(n) - zp
        lam = ( am*pn + bm*qn ) / dd
        mu  = ( bm*pn - am*qn ) / dd

        ! ux(n) = lam*ux(m) + mu*uz(m)
        CurRow = CurRow + 1
        CMat % Cols(CurNZ+1) = dofs * (Perm(n) - 1) + 1
        CMat % Cols(CurNZ+2) = dofs * (RefIdx - 1) + 1
        CMat % Cols(CurNZ+3) = dofs * (RefIdx - 1) + 3
        CMat % Values(CurNZ+1:CurNZ+3) = (/ 1.0_dp, -lam, -mu /)
        CurNZ = CurNZ + 3
        CMat % Rows(CurRow + 1) = CurNZ + 1

        ! uz(n) = -mu*ux(m) + lam*uz(m)
        CurRow = CurRow + 1
        CMat % Cols(CurNZ+1) = dofs * (Perm(n) - 1) + 3
        CMat % Cols(CurNZ+2) = dofs * (RefIdx - 1) + 1
        CMat % Cols(CurNZ+3) = dofs * (RefIdx - 1) + 3
        CMat % Values(CurNZ+1:CurNZ+3) = (/ 1.0_dp, mu, -lam /)
        CurNZ = CurNZ + 3
        CMat % Rows(CurRow + 1) = CurNZ + 1
      END DO

    CASE ( 'Distributing', 'distributing', 'DISTRIBUTING' )
      DO d = dofStart, dofEnd
        CurRow = CurRow + 1

        ! Weighted boundary nodes: +w_i
        DO i = 1, nUnique
          n = UniqueNodes(i)
          CurNZ = CurNZ + 1
          CMat % Cols(CurNZ)   = dofs * (Perm(n) - 1) + d
          CMat % Values(CurNZ) = Weights(i)
        END DO

        ! Reference node DOF: -1.0
        CurNZ = CurNZ + 1
        CMat % Cols(CurNZ)   = dofs * (RefIdx - 1) + d
        CMat % Values(CurNZ) = -1.0d0

        CMat % Rows(CurRow + 1) = CurNZ + 1
      END DO
    END SELECT

    DEALLOCATE( UniqueNodes, Weights )
  END DO

  ! .TRUE.: move the values together with their column numbers
  CALL CRS_SortMatrix( CMat, .TRUE. )
  A % ConstraintMatrix => CMat
  CALL Info('MPCoupling', 'Built ConstraintMatrix with ' // TRIM(I2S(TotalConstraintRows)) // ' rows.', Level=5)

  DEALLOCATE( NodeMask, NodalArea )

END SUBROUTINE MPCoupling
