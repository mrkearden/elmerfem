SUBROUTINE NTSContactSolver( Model, Solver, dt, TransientSimulation )
  USE DefUtils
  IMPLICIT NONE

  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  !----------------------------------------------------------------------------
  ! Local Variables
  !----------------------------------------------------------------------------
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Variable_t), POINTER :: DispVar
  TYPE(Matrix_t), POINTER :: StiffMatrix
  REAL(KIND=dp), POINTER :: ForceVector(:), DispVals(:)
  INTEGER, POINTER :: DispPerm(:)
  TYPE(Element_t), POINTER :: Elem
  TYPE(ValueList_t), POINTER :: Params

  INTEGER :: i, j, k, DOFs
  INTEGER :: ipair, NoPairs
  CHARACTER(LEN=MAX_NAME_LEN) :: StrKey
  INTEGER :: SlaveBC, MasterBC
  INTEGER :: nS, nM1, nM2, nNodes
  INTEGER :: nElem, bStart, bCount
  INTEGER :: GlobalNodes(3), DoFIdx(6)
  INTEGER :: BestM1, BestM2
  INTEGER :: ActiveCount
    INTEGER :: bUnit, ios, eId, bcId, p1, p2, eType, n1, n2, n3
  CHARACTER(LEN=512) :: bFile

  REAL(KIND=dp) :: k_n, MaxGap, MinGap
  REAL(KIND=dp) :: xS, yS, x1, y1, x2, y2
  REAL(KIND=dp) :: tx, ty, L_seg, L2, xi, xi_clamped
  REAL(KIND=dp) :: xP, yP, dx, dy, dist, BestDist
  REAL(KIND=dp) :: nx, ny, g_n, BestGn, BestXi, BestNx, BestNy
  REAL(KIND=dp) :: N_vec(3), N_mat(3,3)
  REAL(KIND=dp) :: f_c(6), K_c(6,6)
  REAL(KIND=dp) :: AreaWeight, x1_0, y1_0, x2_0, y2_0, L_elem
  LOGICAL :: Found, IsSlave, IsMaster, FlipNormal

  INTEGER, ALLOCATABLE :: SlaveNodes(:)
  LOGICAL, ALLOCATABLE :: VisitedNode(:)
  INTEGER :: nSlave, SlaveCount

  INTEGER, ALLOCATABLE :: MasterSegs(:,:)
  INTEGER :: nMasterSegs, SegCount

  
  REAL(KIND=dp), ALLOCATABLE :: MasterSgn(:)   ! +1/-1: orients CCW normal outward
  REAL(KIND=dp) :: XiTol, cx, cy, mx, my, sgn, dotU, g_ref
  REAL(KIND=dp) :: GapTol, MinGapAny, gBest
  ! Snapshot of matrix structure / companion arrays (see "structure change" below)
  INTEGER, ALLOCATABLE :: OldRows(:), OldCols(:)
  REAL(KIND=dp), ALLOCATABLE :: OldMass(:), OldDamp(:), OldBulk(:)
  LOGICAL :: HaveOld, HasMass, HasDamp, HasBulk
  INTEGER :: nRowsM, nOldNz, nNewNz
  INTEGER :: nProj, MinActive, nForced, iBest
  INTEGER, ALLOCATABLE :: SlM1(:), SlM2(:)
  TYPE(Variable_t), POINTER :: GapVar, LoadVar, ForceVar
  REAL(KIND=dp), POINTER :: GapVals(:), LoadVals(:), ForceVals(:)
  INTEGER, POINTER :: OutPerm(:)
  REAL(KIND=dp), ALLOCATABLE :: NodeTrib(:)
  REAL(KIND=dp) :: Fn, Lseg
  INTEGER :: nAll
  REAL(KIND=dp), ALLOCATABLE :: SlGn(:), SlXi(:), SlNx(:), SlNy(:)
  LOGICAL, ALLOCATABLE :: SlAct(:)
  INTEGER :: par, pk, nPar, q, nBulk, nFallback
  LOGICAL :: has1, has2, OrientOK

  ! --- Coulomb friction (penalty / stick-slip with an anchor point on the master)
  REAL(KIND=dp) :: Mu, k_t, CurTime
  REAL(KIND=dp), SAVE :: LastTime = -1.0e30_dp
  INTEGER, ALLOCATABLE, SAVE :: CAncN(:,:,:), PAncN(:,:,:)
  REAL(KIND=dp), ALLOCATABLE, SAVE :: CAncW(:,:,:), PAncW(:,:,:)
  LOGICAL, ALLOCATABLE, SAVE :: CAncOK(:,:), PAncOK(:,:)
  TYPE(Variable_t), POINTER :: FricVar
  REAL(KIND=dp), POINTER :: FricVals(:)
  INTEGER :: fa1, fa2, fB1, fB2, FNode(3), FDof(6), nStick, nSlip
  REAL(KIND=dp) :: fwa1, fwa2, fxi, fxi2, Pc(2), Xa(2), dvc(2), Xr(2), gt, gtr, Flim, fs
  REAL(KIND=dp) :: fxa(2), fxp(2), Nf(3), Floc(6), Kloc(6,6)
  LOGICAL :: fFound

  INTEGER :: nRawSlave, nRawMaster
  INTEGER :: cHist(20), cid
  cHist = 0
  nRawSlave = 0
  nRawMaster = 0

  !----------------------------------------------------------------------------
  ! 1. Access Mesh, Displacement variable, and target ElasticSolver matrix/RHS
  !----------------------------------------------------------------------------
  Mesh => Solver % Mesh
  IF ( .NOT. ASSOCIATED(Mesh) ) RETURN

  DispVar => VariableGet( Mesh % Variables, 'Displacement' )
  IF ( .NOT. ASSOCIATED(DispVar) ) THEN
    CALL Fatal( 'NTSContactSolver', 'Displacement variable not found.' )
  END IF

  DispPerm => DispVar % Perm
  DispVals => DispVar % Values
  DOFs     =  DispVar % DOFs

  ! Target the ElasticSolver that owns Displacement
  IF ( .NOT. ASSOCIATED( DispVar % Solver ) ) THEN
    CALL Fatal( 'NTSContactSolver', 'Displacement variable has no owning Solver.' )
  END IF

  StiffMatrix => DispVar % Solver % Matrix
  ForceVector => DispVar % Solver % Matrix % RHS

  IF ( .NOT. ASSOCIATED(StiffMatrix) .OR. .NOT. ASSOCIATED(ForceVector) ) THEN
    CALL Fatal( 'NTSContactSolver', 'Target Solver Matrix or RHS is not allocated.' )
  END IF

  !----------------------------------------------------------------------------
  ! Structure change.  Adding slave-master couplings adds NEW nonzeros, so Elmer
  ! converts the CRS matrix to list format and back.  Arrays stored in the same
  ! layout as Values (MassValues, DampValues, BulkValues) are not resized by
  ! that.  In a transient run, or with "Calculate Loads", they are then shorter
  ! than the new matrix and Elmer reads past their end (segfault).  So we
  ! snapshot the structure and these arrays now, and rebuild them in the new
  ! layout at the end of the call.
  !----------------------------------------------------------------------------
  HaveOld = .FALSE.;  HasMass = .FALSE.;  HasDamp = .FALSE.;  HasBulk = .FALSE.
  nRowsM = 0;  nOldNz = 0;  nNewNz = 0
  IF ( StiffMatrix % Format == MATRIX_CRS ) THEN
    nRowsM = StiffMatrix % NumberOfRows
    nOldNz = StiffMatrix % Rows( nRowsM + 1 ) - 1
    ALLOCATE( OldRows(nRowsM + 1), OldCols(nOldNz) )
    OldRows = StiffMatrix % Rows( 1:nRowsM + 1 )
    OldCols = StiffMatrix % Cols( 1:nOldNz )
    IF ( ASSOCIATED( StiffMatrix % MassValues ) ) THEN
      IF ( SIZE( StiffMatrix % MassValues ) >= nOldNz ) THEN
        HasMass = .TRUE.
        ALLOCATE( OldMass(nOldNz) )
        OldMass = StiffMatrix % MassValues( 1:nOldNz )
      END IF
    END IF
    IF ( ASSOCIATED( StiffMatrix % DampValues ) ) THEN
      IF ( SIZE( StiffMatrix % DampValues ) >= nOldNz ) THEN
        HasDamp = .TRUE.
        ALLOCATE( OldDamp(nOldNz) )
        OldDamp = StiffMatrix % DampValues( 1:nOldNz )
      END IF
    END IF
    IF ( ASSOCIATED( StiffMatrix % BulkValues ) ) THEN
      IF ( SIZE( StiffMatrix % BulkValues ) >= nOldNz ) THEN
        HasBulk = .TRUE.
        ALLOCATE( OldBulk(nOldNz) )
        OldBulk = StiffMatrix % BulkValues( 1:nOldNz )
      END IF
    END IF
    HaveOld = .TRUE.
  END IF

  Params => GetSolverParams()

  !----------------------------------------------------------------------------
  ! 2. Read contact pair configuration from Solver block
  !----------------------------------------------------------------------------
 Params => GetSolverParams()

  ! Read how many contact pairs are defined (defaults to 1 if omitted)
  NoPairs = GetInteger( Params, 'Number of Contact Pairs', Found )
  IF ( .NOT. Found ) NoPairs = 1



  !----------------------------------------------------------------------------
  ! Output fields (nodal, written to the .vtu by the result output solver):
  !   Displacement Contact Gap   signed normal gap at slave nodes (<0 = penetration)
  !   Displacement Contact Load  contact pressure at slave nodes  (force / tributary length)
  !   Displacement Contact Force normal contact force at slave nodes (per unit thickness)
  ! Created once, then reset to zero at the start of every call.
  !----------------------------------------------------------------------------
  nAll = Mesh % NumberOfNodes
  GapVar => VariableGet( Mesh % Variables, 'Displacement Contact Gap' )
  IF ( .NOT. ASSOCIATED( GapVar ) ) THEN
    ALLOCATE( OutPerm(nAll), GapVals(nAll), LoadVals(nAll), ForceVals(nAll), FricVals(nAll) )
    DO i = 1, nAll
      OutPerm(i) = i
    END DO
    GapVals = 0.0_dp;  LoadVals = 0.0_dp;  ForceVals = 0.0_dp;  FricVals = 0.0_dp
    CALL VariableAdd( Mesh % Variables, Mesh, Solver, 'Displacement Contact Gap',   1, GapVals,   OutPerm )
    CALL VariableAdd( Mesh % Variables, Mesh, Solver, 'Displacement Contact Load',  1, LoadVals,  OutPerm )
    CALL VariableAdd( Mesh % Variables, Mesh, Solver, 'Displacement Contact Force', 1, ForceVals, OutPerm )
    CALL VariableAdd( Mesh % Variables, Mesh, Solver, 'Displacement Contact Friction', 1, FricVals, OutPerm )
    GapVar => VariableGet( Mesh % Variables, 'Displacement Contact Gap' )
  END IF
  LoadVar  => VariableGet( Mesh % Variables, 'Displacement Contact Load' )
  ForceVar => VariableGet( Mesh % Variables, 'Displacement Contact Force' )
  FricVar  => VariableGet( Mesh % Variables, 'Displacement Contact Friction' )
  IF ( .NOT. ASSOCIATED( GapVar ) .OR. .NOT. ASSOCIATED( LoadVar ) .OR. &
       .NOT. ASSOCIATED( ForceVar ) ) THEN
    CALL Fatal( 'NTSContactSolver', 'Could not create contact output variables.' )
  END IF
  GapVar % Values   = 0.0_dp
  LoadVar % Values  = 0.0_dp
  ForceVar % Values = 0.0_dp
  IF ( ASSOCIATED( FricVar ) ) FricVar % Values = 0.0_dp

  !----------------------------------------------------------------------------
  ! Friction history.  Each slave node keeps an "anchor": a material point on the
  ! master (master nodes + weights).  The tangential spring connects the slave
  ! node to its anchor; if the spring force exceeds mu*Fn the node slides and the
  ! anchor is dragged along behind it.  The committed anchors (CAnc) are the ones
  ! at the end of the previous time step; the pending ones (PAnc) are updated on
  ! every call and become committed when the time advances.  Friction therefore
  ! needs a transient or scanning run with several steps.
  !----------------------------------------------------------------------------
  CurTime = GetTime()
  IF ( ALLOCATED( CAncOK ) ) THEN
    IF ( SIZE( CAncOK, 1 ) /= nAll .OR. SIZE( CAncOK, 2 ) /= NoPairs ) THEN
      DEALLOCATE( CAncN, CAncW, CAncOK, PAncN, PAncW, PAncOK )
    END IF
  END IF
  IF ( .NOT. ALLOCATED( CAncOK ) ) THEN
    ALLOCATE( CAncN(2,nAll,NoPairs), CAncW(2,nAll,NoPairs), CAncOK(nAll,NoPairs), &
              PAncN(2,nAll,NoPairs), PAncW(2,nAll,NoPairs), PAncOK(nAll,NoPairs) )
    CAncN = 0;  CAncW = 0.0_dp;  CAncOK = .FALSE.
    PAncN = 0;  PAncW = 0.0_dp;  PAncOK = .FALSE.
    LastTime = CurTime
  ELSE IF ( ABS( CurTime - LastTime ) > 0.0_dp ) THEN
    CAncN = PAncN;  CAncW = PAncW;  CAncOK = PAncOK       ! commit previous step
    LastTime = CurTime
  END IF

  DO ipair = 1, NoPairs
    !--------------------------------------------------------------------------
    ! 2. Read contact pair configuration from Solver block
    !--------------------------------------------------------------------------
    WRITE( StrKey, '(A,I0)' ) 'Slave Boundary ', ipair
    SlaveBC = GetInteger( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) SlaveBC = GetInteger( Params, 'Slave Boundary', Found )
    IF ( .NOT. Found ) THEN
      CALL Fatal( 'NTSContactSolver', 'Missing "Slave Boundary" in Solver block.' )
    END IF

    WRITE( StrKey, '(A,I0)' ) 'Master Boundary ', ipair
    MasterBC = GetInteger( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) MasterBC = GetInteger( Params, 'Master Boundary', Found )
    IF ( .NOT. Found ) THEN
      CALL Fatal( 'NTSContactSolver', 'Missing "Master Boundary" in Solver block.' )
    END IF

    WRITE( StrKey, '(A,I0)' ) 'Penalty Stiffness ', ipair
    k_n = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) k_n = GetConstReal( Params, 'Penalty Stiffness', Found )
    IF ( .NOT. Found ) k_n = 1.0e5_dp

    WRITE( StrKey, '(A,I0)' ) 'Contact Xi Tolerance ', ipair
    XiTol = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) XiTol = GetConstReal( Params, 'Contact Xi Tolerance', Found )
    IF ( .NOT. Found ) XiTol = 0.02_dp

    ! Numerical tolerance for tangency (NOT a penetration-depth cutoff): a node
    ! whose gap is within +GapTol of zero counts as touching.  Without it, bodies
    ! that start exactly tangent (gap = 0 +/- round-off) show NO contact in the
    ! first iteration, the master is then free to move, and it tunnels through.
    WRITE( StrKey, '(A,I0)' ) 'Contact Activation Gap ', ipair
    GapTol = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) GapTol = GetConstReal( Params, 'Contact Activation Gap', Found )
    IF ( .NOT. Found ) GapTol = 1.0e-6_dp

    ! Minimum number of slave nodes kept in contact.  If fewer nodes than this
    ! are touching/penetrating, the slave nodes with the smallest gap (that
    ! project onto the master) are activated until the count is reached.
    WRITE( StrKey, '(A,I0)' ) 'Minimum Active Set ', ipair
    MinActive = GetInteger( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) MinActive = GetInteger( Params, 'Minimum Active Set', Found )
    IF ( .NOT. Found ) MinActive = 0

    WRITE( StrKey, '(A,I0)' ) 'Flip Master Normal ', ipair
    FlipNormal = GetLogical( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) FlipNormal = GetLogical( Params, 'Flip Master Normal', Found )
    IF ( .NOT. Found ) FlipNormal = .FALSE.

    ! Coulomb friction (0 = frictionless).  k_t is the tangential penalty
    ! stiffness; it defaults to the normal penalty stiffness.
    WRITE( StrKey, '(A,I0)' ) 'Friction Coefficient ', ipair
    Mu = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) Mu = GetConstReal( Params, 'Friction Coefficient', Found )
    IF ( .NOT. Found ) Mu = 0.0_dp
    WRITE( StrKey, '(A,I0)' ) 'Tangential Penalty Stiffness ', ipair
    k_t = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) k_t = GetConstReal( Params, 'Tangential Penalty Stiffness', Found )
    IF ( .NOT. Found ) k_t = k_n

  ! 3. Collect unique Slave nodes and Master 2-node segments directly from
  !    mesh/mesh.boundary (bypasses Elmer BoundaryInfo filtering)
  !----------------------------------------------------------------------------


  nNodes = Mesh % NumberOfNodes
  ALLOCATE( VisitedNode(nNodes) )
  VisitedNode = .FALSE.

  bFile = TRIM(Mesh % Name) // '/mesh.boundary'

  ! First pass: count unique slave nodes and master segments
  nSlave = 0
  nMasterSegs = 0
  OPEN( NEWUNIT=bUnit, FILE=TRIM(bFile), STATUS='OLD', ACTION='READ', IOSTAT=ios )
  IF ( ios /= 0 ) THEN
    CALL Fatal( 'NTSContactSolver', 'Could not open ' // TRIM(bFile) )
  END IF

  DO
    READ( bUnit, *, IOSTAT=ios ) eId, bcId, p1, p2, eType, n1, n2
    IF ( ios /= 0 ) EXIT
    IF ( bcId == SlaveBC ) THEN
      IF ( eType == 203 ) THEN
        BACKSPACE(bUnit)
        READ( bUnit, *, IOSTAT=ios ) eId, bcId, p1, p2, eType, n1, n2, n3
        IF ( n3 >= 1 .AND. n3 <= nNodes ) THEN
          IF ( .NOT. VisitedNode(n3) .AND. DispPerm(n3) > 0 ) THEN
            VisitedNode(n3) = .TRUE.
            nSlave = nSlave + 1
          END IF
        END IF
      END IF
      IF ( n1 >= 1 .AND. n1 <= nNodes ) THEN
        IF ( .NOT. VisitedNode(n1) .AND. DispPerm(n1) > 0 ) THEN
          VisitedNode(n1) = .TRUE.
          nSlave = nSlave + 1
        END IF
      END IF
      IF ( n2 >= 1 .AND. n2 <= nNodes ) THEN
        IF ( .NOT. VisitedNode(n2) .AND. DispPerm(n2) > 0 ) THEN
          VisitedNode(n2) = .TRUE.
          nSlave = nSlave + 1
        END IF
      END IF
    ELSE IF ( bcId == MasterBC ) THEN
      IF ( eType == 202 .OR. eType == 203 ) THEN
        nMasterSegs = nMasterSegs + 1
      END IF
    END IF
  END DO

  IF ( nSlave == 0 .OR. nMasterSegs == 0 ) THEN
    CLOSE(bUnit)
    CALL Warn( 'NTSContactSolver', 'Zero slave nodes or master segments found in mesh.boundary.' )
    DEALLOCATE( VisitedNode )
    CYCLE
  END IF

  ALLOCATE( SlaveNodes(nSlave) )
  ALLOCATE( MasterSegs(2, nMasterSegs) )
  ALLOCATE( MasterSgn(nMasterSegs) )
  ALLOCATE( SlM1(nSlave), SlM2(nSlave), SlGn(nSlave), SlXi(nSlave), &
            SlNx(nSlave), SlNy(nSlave), SlAct(nSlave) )
  nBulk = Mesh % NumberOfBulkElements
  nFallback = 0

  SlaveCount = 0
  DO k = 1, nNodes
    IF ( VisitedNode(k) ) THEN
      SlaveCount = SlaveCount + 1
      SlaveNodes(SlaveCount) = k
    END IF
  END DO
  DEALLOCATE( VisitedNode )

  ! Second pass: populate MasterSegs
  REWIND(bUnit)
  SegCount = 0
  DO
    READ( bUnit, *, IOSTAT=ios ) eId, bcId, p1, p2, eType, n1, n2
    IF ( ios /= 0 ) EXIT
    IF ( bcId == MasterBC ) THEN
      IF ( eType == 202 .OR. eType == 203 ) THEN
        SegCount = SegCount + 1
        MasterSegs(1, SegCount) = n1
        MasterSegs(2, SegCount) = n2

        ! Orient this segment's normal OUTWARD from the master body using the
        ! parent (bulk) element listed in mesh.boundary.  Boundary elements from
        ! Gmsh/ElmerGrid are NOT guaranteed to run counter-clockwise, so a fixed
        ! "rotate tangent 90 deg CCW" normal points the wrong way on some/all
        ! segments, which makes non-contacting nodes look penetrated.
        OrientOK = .FALSE.
        par = p1
        IF ( par < 1 .OR. par > nBulk ) par = p2
        IF ( par >= 1 .AND. par <= nBulk ) THEN
          Elem => Mesh % Elements(par)
          nPar = Elem % TYPE % NumberOfNodes
          cx = 0.0_dp;  cy = 0.0_dp
          has1 = .FALSE.;  has2 = .FALSE.
          DO q = 1, nPar
            pk = Elem % NodeIndexes(q)
            cx = cx + Mesh % Nodes % x(pk)
            cy = cy + Mesh % Nodes % y(pk)
            IF ( pk == n1 ) has1 = .TRUE.
            IF ( pk == n2 ) has2 = .TRUE.
          END DO
          IF ( has1 .AND. has2 ) THEN     ! sanity: parent really owns this edge
            cx = cx / nPar;  cy = cy / nPar
            x1_0 = Mesh % Nodes % x(n1);  y1_0 = Mesh % Nodes % y(n1)
            x2_0 = Mesh % Nodes % x(n2);  y2_0 = Mesh % Nodes % y(n2)
            mx = 0.5_dp*(x1_0 + x2_0);  my = 0.5_dp*(y1_0 + y2_0)
            ! CCW normal = (-ty, tx); outward if it points away from centroid
            IF ( -(y2_0 - y1_0)*(mx - cx) + (x2_0 - x1_0)*(my - cy) < 0.0_dp ) THEN
              MasterSgn(SegCount) = -1.0_dp
            ELSE
              MasterSgn(SegCount) =  1.0_dp
            END IF
            OrientOK = .TRUE.
          END IF
        END IF
        IF ( .NOT. OrientOK ) THEN
          nFallback = nFallback + 1
          MasterSgn(SegCount) = 1.0_dp
          IF ( FlipNormal ) MasterSgn(SegCount) = -1.0_dp
        END IF
      END IF
    END IF
  END DO
  CLOSE(bUnit)

  ! Tributary length of each slave node, used for contact pressure = force / length.
  ! Linear segment: L/2 per end node.  Quadratic: L/6 per corner, 2L/3 at mid node.
  ALLOCATE( NodeTrib(nAll) )
  NodeTrib = 0.0_dp
  OPEN( NEWUNIT=bUnit, FILE=TRIM(bFile), STATUS='OLD', ACTION='READ', IOSTAT=ios )
  IF ( ios == 0 ) THEN
    DO
      READ( bUnit, *, IOSTAT=ios ) eId, bcId, p1, p2, eType, n1, n2
      IF ( ios /= 0 ) EXIT
      IF ( bcId /= SlaveBC ) CYCLE
      IF ( eType /= 202 .AND. eType /= 203 ) CYCLE
      n3 = 0
      IF ( eType == 203 ) THEN
        BACKSPACE(bUnit)
        READ( bUnit, *, IOSTAT=ios ) eId, bcId, p1, p2, eType, n1, n2, n3
        IF ( ios /= 0 ) EXIT
      END IF
      IF ( n1 < 1 .OR. n1 > nAll .OR. n2 < 1 .OR. n2 > nAll ) CYCLE
      x1 = Mesh % Nodes % x(n1);  y1 = Mesh % Nodes % y(n1)
      x2 = Mesh % Nodes % x(n2);  y2 = Mesh % Nodes % y(n2)
      IF ( DispPerm(n1) > 0 ) THEN
        x1 = x1 + DispVals( DOFs * (DispPerm(n1) - 1) + 1 )
        y1 = y1 + DispVals( DOFs * (DispPerm(n1) - 1) + 2 )
      END IF
      IF ( DispPerm(n2) > 0 ) THEN
        x2 = x2 + DispVals( DOFs * (DispPerm(n2) - 1) + 1 )
        y2 = y2 + DispVals( DOFs * (DispPerm(n2) - 1) + 2 )
      END IF
      Lseg = SQRT( (x2 - x1)**2 + (y2 - y1)**2 )
      IF ( eType == 203 .AND. n3 >= 1 .AND. n3 <= nAll ) THEN
        NodeTrib(n1) = NodeTrib(n1) + Lseg / 6.0_dp
        NodeTrib(n2) = NodeTrib(n2) + Lseg / 6.0_dp
        NodeTrib(n3) = NodeTrib(n3) + 2.0_dp * Lseg / 3.0_dp
      ELSE
        NodeTrib(n1) = NodeTrib(n1) + 0.5_dp * Lseg
        NodeTrib(n2) = NodeTrib(n2) + 0.5_dp * Lseg
      END IF
    END DO
    CLOSE(bUnit)
  END IF

  IF ( nFallback > 0 ) THEN
    WRITE( Message, '(A,I0,A)' ) 'Could not orient ', nFallback, &
        ' master segments from parent elements; using Flip Master Normal.'
    CALL Warn( 'NTSContactSolver', Message )
  END IF
  !----------------------------------------------------------------------------
  ! 4. Node-to-Segment Projection & Symmetric Penalty Assembly
  !----------------------------------------------------------------------------
  ActiveCount = 0
  nProj = 0
  MinGap = 1.0e30_dp
  MinGapAny = 1.0e30_dp

  DO i = 1, nSlave
    nS = SlaveNodes(i)

    ! Deformed coordinates of slave node S
    xS = Mesh % Nodes % x(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 1 )
    yS = Mesh % Nodes % y(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 2 )

    BestDist = 1.0e30_dp
    BestM1   = -1
    BestM2   = -1
    BestGn   = 1.0e30_dp
    BestXi   = 0.0_dp
    BestNx   = 0.0_dp
    BestNy   = 0.0_dp

    ! Find nearest deformed master segment
    DO j = 1, nMasterSegs
      nM1 = MasterSegs(1, j)
      nM2 = MasterSegs(2, j)
      IF ( DispPerm(nM1) <= 0 .OR. DispPerm(nM2) <= 0 ) CYCLE

      x1 = Mesh % Nodes % x(nM1) + DispVals( DOFs * (DispPerm(nM1) - 1) + 1 )
      y1 = Mesh % Nodes % y(nM1) + DispVals( DOFs * (DispPerm(nM1) - 1) + 2 )
      x2 = Mesh % Nodes % x(nM2) + DispVals( DOFs * (DispPerm(nM2) - 1) + 1 )
      y2 = Mesh % Nodes % y(nM2) + DispVals( DOFs * (DispPerm(nM2) - 1) + 2 )

      tx = x2 - x1
      ty = y2 - y1
      L2 = tx*tx + ty*ty
      IF ( L2 <= 1.0e-24_dp ) CYCLE
      L_seg = SQRT(L2)

      ! Natural coordinate xi along segment [0, 1]
      xi = ( (xS - x1)*tx + (yS - y1)*ty ) / L2

      ! Node must project onto the segment (small tolerance for shared corners).
      ! Previously the projection was clamped to the end points, so a node far
      ! beyond a segment was still tested against that segment's infinite normal.
      IF ( xi < -XiTol .OR. xi > 1.0_dp + XiTol ) CYCLE
      xi_clamped = MAX( 0.0_dp, MIN( 1.0_dp, xi ) )

      xP = x1 + xi_clamped * tx
      yP = y1 + xi_clamped * ty

      dx = xS - xP
      dy = yS - yP
      dist = SQRT( dx*dx + dy*dy )

      IF ( dist < BestDist ) THEN
        ! Outward unit normal of segment (rotate tangent 90 deg CCW)
        nx = -MasterSgn(j) * ty / L_seg
        ny =  MasterSgn(j) * tx / L_seg

        ! Signed gap: negative means slave penetrated past master face
        g_n = dx * nx + dy * ny

        BestDist = dist
        BestM1   = nM1
        BestM2   = nM2
        BestGn   = g_n
        BestXi   = xi_clamped
        BestNx   = nx
        BestNy   = ny
      END IF
    END DO

    ! Store the projection result for this slave node
    SlM1(i) = BestM1
    SlM2(i) = BestM2
    SlGn(i) = BestGn
    SlXi(i) = BestXi
    SlNx(i) = BestNx
    SlNy(i) = BestNy
    SlAct(i) = .FALSE.
    IF ( BestM1 > 0 ) THEN
      nProj = nProj + 1
      IF ( BestGn < MinGapAny ) MinGapAny = BestGn
      IF ( BestGn < GapTol ) THEN       ! touching or penetrating, no depth cutoff
        SlAct(i) = .TRUE.
        ActiveCount = ActiveCount + 1
      END IF
    END IF
  END DO

  ! Enforce the minimum active set: activate the closest projected nodes
  nForced = 0
  DO WHILE ( ActiveCount < MinActive )
    iBest = 0
    gBest = 1.0e30_dp
    DO i = 1, nSlave
      IF ( SlAct(i) .OR. SlM1(i) <= 0 ) CYCLE
      IF ( SlGn(i) < gBest ) THEN
        gBest = SlGn(i)
        iBest = i
      END IF
    END DO
    IF ( iBest == 0 ) EXIT
    SlAct(iBest) = .TRUE.
    ActiveCount = ActiveCount + 1
    nForced = nForced + 1
  END DO

  ! Fill output fields (values reflect the iterate this call was linearised about)
  DO i = 1, nSlave
    nS = SlaveNodes(i)
    IF ( SlM1(i) > 0 ) GapVar % Values( nS ) = SlGn(i)
    IF ( SlAct(i) ) THEN
      Fn = -k_n * SlGn(i)
      ForceVar % Values( nS ) = Fn
      IF ( NodeTrib(nS) > 1.0e-30_dp ) LoadVar % Values( nS ) = Fn / NodeTrib(nS)
    END IF
  END DO

  ! Assemble penalty contributions for every active slave node
  DO i = 1, nSlave
    IF ( .NOT. SlAct(i) ) CYCLE
    nS     = SlaveNodes(i)
    BestM1 = SlM1(i)
    BestM2 = SlM2(i)
    BestGn = SlGn(i)
    BestXi = SlXi(i)
    BestNx = SlNx(i)
    BestNy = SlNy(i)
    IF ( BestGn < MinGap ) MinGap = BestGn
    IF ( .TRUE. ) THEN

      ! Local vector of shape weights: [ +1 (Slave), -(1-xi) (M1), -xi (M2) ]
      N_vec(1) =  1.0_dp
      N_vec(2) = -(1.0_dp - BestXi)
      N_vec(3) = -BestXi

      GlobalNodes(1) = nS
      GlobalNodes(2) = BestM1
      GlobalNodes(3) = BestM2

      DO k = 1, 3
        DoFIdx(2*k - 1) = DOFs * (DispPerm(GlobalNodes(k)) - 1) + 1
        DoFIdx(2*k)     = DOFs * (DispPerm(GlobalNodes(k)) - 1) + 2
      END DO

      ! Equal-and-opposite penalty force residual:
      !   f_c = -k_n * g_n * [ n, -(1-xi)*n, -xi*n ]
      !   Since g_n < 0, -k_n * g_n > 0 pushes Slave along +n and Master along -n.
      ! The system is solved for TOTAL displacement u, and K_c*u is added to the
      ! matrix, so the RHS must carry only the gap at zero displacement:
      !   g(u) = g_ref + n.sum(N_k u_k)   ->   K_c u = -k_n * g_ref * N n
      ! (Using the current gap here double counts the penetration.)
      dotU = 0.0_dp
      DO k = 1, 3
        dotU = dotU + N_vec(k) * ( BestNx * DispVals(DoFIdx(2*k - 1)) + &
                                   BestNy * DispVals(DoFIdx(2*k)) )
      END DO
      g_ref = BestGn - dotU

      DO k = 1, 3
        f_c(2*k - 1) = -k_n * g_ref * N_vec(k) * BestNx
        f_c(2*k)     = -k_n * g_ref * N_vec(k) * BestNy
      END DO

      ! Consistent normal tangent stiffness:
      !   K_c = k_n * (N_vec * N_vec^T) (x) (n * n^T)
      DO j = 1, 3
        DO k = 1, 3
          N_mat(j, k) = k_n * N_vec(j) * N_vec(k)
          K_c(2*j - 1, 2*k - 1) = N_mat(j, k) * BestNx * BestNx
          K_c(2*j - 1, 2*k)     = N_mat(j, k) * BestNx * BestNy
          K_c(2*j,     2*k - 1) = N_mat(j, k) * BestNy * BestNx
          K_c(2*j,     2*k)     = N_mat(j, k) * BestNy * BestNy
        END DO
      END DO

      ! Assemble into ElasticSolver global matrix & RHS
      ! Assemble into ElasticSolver global matrix & RHS
      DO j = 1, 6
        IF ( DoFIdx(j) < 1 .OR. DoFIdx(j) > StiffMatrix % NumberOfRows ) CYCLE
        ForceVector( DoFIdx(j) ) = ForceVector( DoFIdx(j) ) + f_c(j)
        DO k = 1, 6
          IF ( DoFIdx(k) < 1 .OR. DoFIdx(k) > StiffMatrix % NumberOfRows ) CYCLE
          CALL AddToMatrixElement( StiffMatrix, DoFIdx(j), DoFIdx(k), K_c(j, k) )
        END DO
      END DO
    END IF
  END DO

  !----------------------------------------------------------------------------
  ! 4e. Coulomb friction: stick = tangential spring to the anchor point,
  !     slip = constant force mu*Fn opposing the slip, anchor dragged behind.
  !----------------------------------------------------------------------------
  IF ( Mu > 0.0_dp ) THEN
    nStick = 0
    nSlip  = 0
    DO i = 1, nSlave
      nS = SlaveNodes(i)
      IF ( .NOT. SlAct(i) ) THEN
        PAncOK(nS, ipair) = .FALSE.
        CYCLE
      END IF

      Fn  = -k_n * SlGn(i)
      fxi = SlXi(i)

      ! Default pending anchor: the current contact point (zero elastic slip)
      PAncN(1,nS,ipair) = SlM1(i)
      PAncN(2,nS,ipair) = SlM2(i)
      PAncW(1,nS,ipair) = 1.0_dp - fxi
      PAncW(2,nS,ipair) = fxi
      PAncOK(nS,ipair)  = .TRUE.
      IF ( Fn <= 0.0_dp ) CYCLE            ! no normal force, no friction
      Flim = Mu * Fn

      ! Anchor used this step: committed one if it exists, else current contact
      fa1 = SlM1(i);  fa2 = SlM2(i);  fwa1 = 1.0_dp - fxi;  fwa2 = fxi
      IF ( CAncOK(nS,ipair) ) THEN
        IF ( CAncN(1,nS,ipair) > 0 .AND. CAncN(2,nS,ipair) > 0 ) THEN
          IF ( DispPerm( CAncN(1,nS,ipair) ) > 0 .AND. DispPerm( CAncN(2,nS,ipair) ) > 0 ) THEN
            fa1 = CAncN(1,nS,ipair);  fa2 = CAncN(2,nS,ipair)
            fwa1 = CAncW(1,nS,ipair);  fwa2 = CAncW(2,nS,ipair)
          END IF
        END IF
      END IF

      ! Current slave and anchor positions; reference (undeformed) slave-anchor vector
      Pc(1) = Mesh % Nodes % x(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 1 )
      Pc(2) = Mesh % Nodes % y(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 2 )
      Xa(1) = fwa1 * ( Mesh % Nodes % x(fa1) + DispVals( DOFs * (DispPerm(fa1) - 1) + 1 ) ) + &
              fwa2 * ( Mesh % Nodes % x(fa2) + DispVals( DOFs * (DispPerm(fa2) - 1) + 1 ) )
      Xa(2) = fwa1 * ( Mesh % Nodes % y(fa1) + DispVals( DOFs * (DispPerm(fa1) - 1) + 2 ) ) + &
              fwa2 * ( Mesh % Nodes % y(fa2) + DispVals( DOFs * (DispPerm(fa2) - 1) + 2 ) )
      dvc = Pc - Xa
      Xr(1) = Mesh % Nodes % x(nS) - ( fwa1 * Mesh % Nodes % x(fa1) + fwa2 * Mesh % Nodes % x(fa2) )
      Xr(2) = Mesh % Nodes % y(nS) - ( fwa1 * Mesh % Nodes % y(fa1) + fwa2 * Mesh % Nodes % y(fa2) )

      tx = -SlNy(i)                         ! unit tangent (normal rotated +90 deg)
      ty =  SlNx(i)
      gt  = dvc(1) * tx + dvc(2) * ty       ! elastic tangential slip
      gtr = Xr(1)  * tx + Xr(2)  * ty       ! same, at zero displacement

      IF ( k_t * ABS( gt ) <= Flim ) THEN
        !--- STICK: K_f = k_t N N^T (x) t t^T ;  RHS carries the zero-displacement part
        nStick = nStick + 1
        Nf(1) = 1.0_dp;  Nf(2) = -fwa1;  Nf(3) = -fwa2
        FNode(1) = nS;  FNode(2) = fa1;  FNode(3) = fa2
        DO k = 1, 3
          FDof(2*k - 1) = DOFs * ( DispPerm(FNode(k)) - 1 ) + 1
          FDof(2*k)     = DOFs * ( DispPerm(FNode(k)) - 1 ) + 2
          Floc(2*k - 1) = -k_t * Nf(k) * gtr * tx
          Floc(2*k)     = -k_t * Nf(k) * gtr * ty
        END DO
        DO j = 1, 3
          DO k = 1, 3
            Kloc(2*j - 1, 2*k - 1) = k_t * Nf(j) * Nf(k) * tx * tx
            Kloc(2*j - 1, 2*k)     = k_t * Nf(j) * Nf(k) * tx * ty
            Kloc(2*j,     2*k - 1) = k_t * Nf(j) * Nf(k) * ty * tx
            Kloc(2*j,     2*k)     = k_t * Nf(j) * Nf(k) * ty * ty
          END DO
        END DO
        CALL AddLocal( 6, FDof, Kloc, Floc, .TRUE. )

        PAncN(1,nS,ipair) = fa1;  PAncN(2,nS,ipair) = fa2
        PAncW(1,nS,ipair) = fwa1;  PAncW(2,nS,ipair) = fwa2
        Flim = k_t * ABS( gt )              ! friction force carried (for output)
      ELSE
        !--- SLIP: constant force mu*Fn opposing the slip (no stiffness)
        nSlip = nSlip + 1
        fs = SIGN( 1.0_dp, gt )
        Nf(1) = 1.0_dp;  Nf(2) = -( 1.0_dp - fxi );  Nf(3) = -fxi
        FNode(1) = nS;  FNode(2) = SlM1(i);  FNode(3) = SlM2(i)
        DO k = 1, 3
          FDof(2*k - 1) = DOFs * ( DispPerm(FNode(k)) - 1 ) + 1
          FDof(2*k)     = DOFs * ( DispPerm(FNode(k)) - 1 ) + 2
          Floc(2*k - 1) = -Flim * fs * Nf(k) * tx
          Floc(2*k)     = -Flim * fs * Nf(k) * ty
        END DO
        CALL AddLocal( 6, FDof, Kloc, Floc, .FALSE. )

        ! Drag the anchor behind the slave: elastic slip = mu*Fn/k_t
        fxp(1) = Pc(1) - SlGn(i) * SlNx(i)
        fxp(2) = Pc(2) - SlGn(i) * SlNy(i)
        fxa(1) = fxp(1) - fs * ( Flim / k_t ) * tx
        fxa(2) = fxp(2) - fs * ( Flim / k_t ) * ty
        CALL ProjectPoint2D( fxa, fB1, fB2, fxi2, fFound )
        IF ( fFound ) THEN
          PAncN(1,nS,ipair) = fB1;  PAncN(2,nS,ipair) = fB2
          PAncW(1,nS,ipair) = 1.0_dp - fxi2;  PAncW(2,nS,ipair) = fxi2
        END IF
      END IF

      IF ( ASSOCIATED( FricVar ) .AND. NodeTrib(nS) > 1.0e-30_dp ) THEN
        FricVar % Values( nS ) = Flim / NodeTrib(nS)       ! friction traction
      END IF
    END DO

    WRITE( Message, '(A,I0,A,I0,A,I0,A)' ) 'Pair ', ipair, ' friction: ', nStick, &
        ' nodes sticking, ', nSlip, ' sliding.'
    CALL Info( 'NTSContactSolver', Message, Level=3 )
  END IF

  WRITE( Message, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES11.3)' ) 'Pair ', ipair, ': ', ActiveCount, &
      ' of ', nSlave, ' slave nodes in contact (', nProj, ' project onto master, ', nForced, &
      ' forced by Minimum Active Set); min signed gap = ', MinGapAny
  CALL Info( 'NTSContactSolver', Message, Level=3 )

  IF ( ALLOCATED( SlaveNodes ) ) DEALLOCATE( SlaveNodes )
  IF ( ALLOCATED( MasterSegs ) ) DEALLOCATE( MasterSegs )
  IF ( ALLOCATED( MasterSgn ) )  DEALLOCATE( MasterSgn )
  IF ( ALLOCATED( NodeTrib ) ) DEALLOCATE( NodeTrib )
  IF ( ALLOCATED( SlM1 ) ) DEALLOCATE( SlM1, SlM2, SlGn, SlXi, SlNx, SlNy, SlAct )

  END DO   ! <--- closes the "DO ipair = 1, NoPairs" loop

  ! Convert List matrix back to CRS ONCE after all contact pairs are assembled
IF ( StiffMatrix % Format == MATRIX_LIST ) THEN
    CALL List_ToCRSMatrix( StiffMatrix )
  END IF

  IF ( StiffMatrix % Format == MATRIX_CRS ) THEN
    StiffMatrix % Ordered = .FALSE.
    CALL CRS_SortMatrix( StiffMatrix )
  END IF

  ! Rebuild the companion arrays in the new (possibly larger) matrix layout
  IF ( HaveOld .AND. StiffMatrix % Format == MATRIX_CRS ) THEN
    nNewNz = StiffMatrix % Rows( nRowsM + 1 ) - 1
    IF ( nNewNz /= nOldNz ) THEN
      WRITE( Message, '(A,I0,A,I0,A)' ) 'Matrix structure grew from ', nOldNz, &
          ' to ', nNewNz, ' entries; remapping mass/damping/bulk arrays.'
      CALL Info( 'NTSContactSolver', Message, Level=4 )
      IF ( HasMass ) CALL RemapArray( OldMass, StiffMatrix % MassValues )
      IF ( HasDamp ) CALL RemapArray( OldDamp, StiffMatrix % DampValues )
      IF ( HasBulk ) CALL RemapArray( OldBulk, StiffMatrix % BulkValues )
    END IF
  END IF

CONTAINS

  SUBROUTINE RemapArray( Old, NewPtr )
    REAL(KIND=dp) :: Old(:)
    REAL(KIND=dp), POINTER :: NewPtr(:)
    REAL(KIND=dp), POINTER :: Tmp(:)
    INTEGER :: r, q, pp, c

    ALLOCATE( Tmp(nNewNz) )
    Tmp = 0.0_dp
    DO r = 1, nRowsM
      DO q = OldRows(r), OldRows(r+1) - 1
        c = OldCols(q)
        DO pp = StiffMatrix % Rows(r), StiffMatrix % Rows(r+1) - 1
          IF ( StiffMatrix % Cols(pp) == c ) THEN
            Tmp(pp) = Old(q)
            EXIT
          END IF
        END DO
      END DO
    END DO
    IF ( ASSOCIATED( NewPtr ) ) DEALLOCATE( NewPtr )
    NewPtr => Tmp
  END SUBROUTINE RemapArray

  ! Add a local force vector (and optionally stiffness) to the global system
  SUBROUTINE AddLocal( nloc, Dof, Kl, fl, UseK )
    INTEGER :: nloc
    INTEGER :: Dof(nloc)
    REAL(KIND=dp) :: Kl(nloc, nloc), fl(nloc)
    LOGICAL :: UseK
    INTEGER :: jj, kk

    DO jj = 1, nloc
      IF ( Dof(jj) < 1 .OR. Dof(jj) > StiffMatrix % NumberOfRows ) CYCLE
      ForceVector( Dof(jj) ) = ForceVector( Dof(jj) ) + fl(jj)
      IF ( .NOT. UseK ) CYCLE
      DO kk = 1, nloc
        IF ( Dof(kk) < 1 .OR. Dof(kk) > StiffMatrix % NumberOfRows ) CYCLE
        CALL AddToMatrixElement( StiffMatrix, Dof(jj), Dof(kk), Kl(jj, kk) )
      END DO
    END DO
  END SUBROUTINE AddLocal

  ! Nearest master segment (on the current configuration) to an arbitrary point.
  ! Same rule as the slave search: the point must project onto the segment.
  SUBROUTINE ProjectPoint2D( Pt, B1, B2, Bxi, Ok )
    REAL(KIND=dp), INTENT(IN) :: Pt(2)
    INTEGER, INTENT(OUT) :: B1, B2
    REAL(KIND=dp), INTENT(OUT) :: Bxi
    LOGICAL, INTENT(OUT) :: Ok
    INTEGER :: jj, m1, m2
    REAL(KIND=dp) :: ax1, ay1, ax2, ay2, ttx, tty, LL2, xx, xxc, ddx, ddy, dd, bd

    B1 = -1;  B2 = -1;  Bxi = 0.0_dp;  Ok = .FALSE.
    bd = 1.0e30_dp
    DO jj = 1, nMasterSegs
      m1 = MasterSegs(1, jj)
      m2 = MasterSegs(2, jj)
      IF ( DispPerm(m1) <= 0 .OR. DispPerm(m2) <= 0 ) CYCLE
      ax1 = Mesh % Nodes % x(m1) + DispVals( DOFs * (DispPerm(m1) - 1) + 1 )
      ay1 = Mesh % Nodes % y(m1) + DispVals( DOFs * (DispPerm(m1) - 1) + 2 )
      ax2 = Mesh % Nodes % x(m2) + DispVals( DOFs * (DispPerm(m2) - 1) + 1 )
      ay2 = Mesh % Nodes % y(m2) + DispVals( DOFs * (DispPerm(m2) - 1) + 2 )
      ttx = ax2 - ax1
      tty = ay2 - ay1
      LL2 = ttx*ttx + tty*tty
      IF ( LL2 <= 1.0e-24_dp ) CYCLE
      xx = ( (Pt(1) - ax1)*ttx + (Pt(2) - ay1)*tty ) / LL2
      IF ( xx < -XiTol .OR. xx > 1.0_dp + XiTol ) CYCLE
      xxc = MAX( 0.0_dp, MIN( 1.0_dp, xx ) )
      ddx = Pt(1) - ( ax1 + xxc*ttx )
      ddy = Pt(2) - ( ay1 + xxc*tty )
      dd  = SQRT( ddx*ddx + ddy*ddy )
      IF ( dd < bd ) THEN
        bd = dd
        B1 = m1;  B2 = m2;  Bxi = xxc
      END IF
    END DO
    Ok = ( B1 > 0 )
  END SUBROUTINE ProjectPoint2D

END SUBROUTINE NTSContactSolver
