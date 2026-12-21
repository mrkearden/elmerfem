SUBROUTINE NTSContactSolver3D( Model, Solver, dt, TransientSimulation )
  !----------------------------------------------------------------------------
  ! 3D node-to-surface penalty contact for Elmer's ElasticSolver.
  !
  ! Slave nodes are projected onto master triangles (quads are split in two).
  ! A slave node is in contact when its signed normal gap to the master surface
  ! is below zero (plus a tiny tangency tolerance); there is NO penetration
  ! depth cutoff.  Master normals are oriented outward using the master body's
  ! parent element from mesh.boundary.
  !
  ! Solver block keywords (all optional except the boundaries); every keyword
  ! also accepts a pair-numbered form, e.g. "Penalty Stiffness 2":
  !   Number of Contact Pairs     = Integer 1
  !   Slave Boundary              = Integer <bc>
  !   Master Boundary             = Integer <bc>
  !   Penalty Stiffness           = Real    (default 1.0e5)
  !   Contact Xi Tolerance        = Real    (default 0.02, barycentric tolerance)
  !   Contact Activation Gap      = Real    (default 1.0e-6, tangency tolerance)
  !   Minimum Active Set          = Integer (default 0)
  !   Flip Master Normal          = Logical (only used if a face cannot be
  !                                          oriented from its parent element)
  !
  ! Output variables (nodal, slave nodes only):
  !   Displacement Contact Gap, Displacement Contact Load (pressure),
  !   Displacement Contact Force (normal force)
  !----------------------------------------------------------------------------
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
  TYPE(Variable_t), POINTER :: DispVar, GapVar, LoadVar, ForceVar
  TYPE(Matrix_t), POINTER :: StiffMatrix
  REAL(KIND=dp), POINTER :: ForceVector(:), DispVals(:)
  REAL(KIND=dp), POINTER :: GapVals(:), LoadVals(:), ForceVals(:)
  INTEGER, POINTER :: DispPerm(:), OutPerm(:)
  TYPE(Element_t), POINTER :: Elem
  TYPE(ValueList_t), POINTER :: Params

  INTEGER :: i, j, k, a, b, DOFs, nAll, nBulk, Phase
  INTEGER :: ipair, NoPairs
  CHARACTER(LEN=MAX_NAME_LEN) :: StrKey
  INTEGER :: SlaveBC, MasterBC
  INTEGER :: bUnit, ios, eId, bcId, p1, p2, eType, nNd, nCorner, nn(9)
  CHARACTER(LEN=512) :: bFile
  LOGICAL :: Found, FlipNormal, SkipPair, OrientOK, has1, has2, has3

  INTEGER :: nSlave, nMasterTris, iS, iM, nTmp, nT, it, t1, t2, t3
  INTEGER :: par, pk, nPar, nFallback, nProj, nForced, ActiveCount, MinActive, iBest
  INTEGER :: nS, BestM1, BestM2, BestM3
  INTEGER :: GlobalNodes(4), DoFIdx(12)

  REAL(KIND=dp) :: k_n, XiTol, GapTol, MinGap, MinGapAny, gBest
  REAL(KIND=dp) :: P(3), Vt(3,3), e1(3), e2(3), nv(3), ap(3), aq(3), cen(3), mid(3)
  REAL(KIND=dp) :: Xc(3,4), dA(3), dB(3), cr(3)
  REAL(KIND=dp) :: nlen, g_n, d00, d01, d11, d20, d21, denom
  REAL(KIND=dp) :: wu, wv, ww, ws, dist, BestDist, BestGn
  REAL(KIND=dp) :: BestW(3), BestN(3)
  REAL(KIND=dp) :: Area, Fn, dotU, g_ref, sgn
  REAL(KIND=dp) :: N_vec(4), f_c(12), K_c(12,12)
  ! --- Coulomb friction (penalty / stick-slip with an anchor point on the master)
  REAL(KIND=dp) :: Mu, k_t, CurTime
  REAL(KIND=dp), SAVE :: LastTime = -1.0e30_dp
  INTEGER, ALLOCATABLE, SAVE :: CAncN(:,:,:), PAncN(:,:,:)
  REAL(KIND=dp), ALLOCATABLE, SAVE :: CAncW(:,:,:), PAncW(:,:,:)
  LOGICAL, ALLOCATABLE, SAVE :: CAncOK(:,:), PAncOK(:,:)
  TYPE(Variable_t), POINTER :: FricVar
  REAL(KIND=dp), POINTER :: FricVals(:)
  INTEGER :: fa(3), fB(3), FNode(4), FDof(12), nStick, nSlip
  REAL(KIND=dp) :: fwa(3), fwB(3), Pc(3), Xa(3), dvc(3), Xr(3), gtv(3), gtr(3), gtn, Flim
  REAL(KIND=dp) :: fxa(3), fxp(3), Nf(4), Floc(12), Kloc(12,12), Tm(3,3), that(3), fnrm(3)
  LOGICAL :: fFound
  ! Snapshot of matrix structure / companion arrays (see "Structure change" below)
  INTEGER, ALLOCATABLE :: OldRows(:), OldCols(:)
  REAL(KIND=dp), ALLOCATABLE :: OldMass(:), OldDamp(:), OldBulk(:)
  LOGICAL :: HaveOld, HasMass, HasDamp, HasBulk
  INTEGER :: nRowsM, nOldNz, nNewNz

  INTEGER, ALLOCATABLE :: SlaveNodes(:), MasterTris(:,:)
  LOGICAL, ALLOCATABLE :: VisitedNode(:)
  REAL(KIND=dp), ALLOCATABLE :: MasterSgn(:), NodeTrib(:)

  INTEGER, ALLOCATABLE :: SlM1(:), SlM2(:), SlM3(:)
  REAL(KIND=dp), ALLOCATABLE :: SlGn(:), SlW(:,:), SlN(:,:)
  LOGICAL, ALLOCATABLE :: SlAct(:)

  !----------------------------------------------------------------------------
  ! 1. Access Mesh, Displacement variable, and target ElasticSolver matrix/RHS
  !----------------------------------------------------------------------------
  Mesh => Solver % Mesh
  IF ( .NOT. ASSOCIATED(Mesh) ) RETURN

  DispVar => VariableGet( Mesh % Variables, 'Displacement' )
  IF ( .NOT. ASSOCIATED(DispVar) ) THEN
    CALL Fatal( 'NTSContactSolver3D', 'Displacement variable not found.' )
  END IF

  DispPerm => DispVar % Perm
  DispVals => DispVar % Values
  DOFs     =  DispVar % DOFs
  IF ( DOFs < 3 ) CALL Fatal( 'NTSContactSolver3D', 'Needs a 3D displacement field (3 DOFs).' )

  IF ( .NOT. ASSOCIATED( DispVar % Solver ) ) THEN
    CALL Fatal( 'NTSContactSolver3D', 'Displacement variable has no owning Solver.' )
  END IF

  StiffMatrix => DispVar % Solver % Matrix
  ForceVector => DispVar % Solver % Matrix % RHS

  IF ( .NOT. ASSOCIATED(StiffMatrix) .OR. .NOT. ASSOCIATED(ForceVector) ) THEN
    CALL Fatal( 'NTSContactSolver3D', 'Target Solver Matrix or RHS is not allocated.' )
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
  nAll  = Mesh % NumberOfNodes
  nBulk = Mesh % NumberOfBulkElements

  NoPairs = GetInteger( Params, 'Number of Contact Pairs', Found )
  IF ( .NOT. Found ) NoPairs = 1

  !----------------------------------------------------------------------------
  ! Output fields (created once, zeroed at the start of every call)
  !----------------------------------------------------------------------------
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
    CALL Fatal( 'NTSContactSolver3D', 'Could not create contact output variables.' )
  END IF
  GapVar % Values   = 0.0_dp
  LoadVar % Values  = 0.0_dp
  ForceVar % Values = 0.0_dp
  IF ( ASSOCIATED( FricVar ) ) FricVar % Values = 0.0_dp

  !----------------------------------------------------------------------------
  ! Friction history.  Each slave node keeps an "anchor": a material point on the
  ! master (master nodes + barycentric weights).  The tangential spring connects
  ! the slave node to its anchor; if the spring force exceeds mu*Fn the node
  ! slides and the anchor is dragged along behind it.  Committed anchors (CAnc)
  ! are those at the end of the previous time step; pending ones (PAnc) are
  ! updated every call and become committed when the time advances.  Friction
  ! therefore needs a transient or scanning run with several steps.
  !----------------------------------------------------------------------------
  CurTime = GetTime()
  IF ( ALLOCATED( CAncOK ) ) THEN
    IF ( SIZE( CAncOK, 1 ) /= nAll .OR. SIZE( CAncOK, 2 ) /= NoPairs ) THEN
      DEALLOCATE( CAncN, CAncW, CAncOK, PAncN, PAncW, PAncOK )
    END IF
  END IF
  IF ( .NOT. ALLOCATED( CAncOK ) ) THEN
    ALLOCATE( CAncN(3,nAll,NoPairs), CAncW(3,nAll,NoPairs), CAncOK(nAll,NoPairs), &
              PAncN(3,nAll,NoPairs), PAncW(3,nAll,NoPairs), PAncOK(nAll,NoPairs) )
    CAncN = 0;  CAncW = 0.0_dp;  CAncOK = .FALSE.
    PAncN = 0;  PAncW = 0.0_dp;  PAncOK = .FALSE.
    LastTime = CurTime
  ELSE IF ( ABS( CurTime - LastTime ) > 0.0_dp ) THEN
    CAncN = PAncN;  CAncW = PAncW;  CAncOK = PAncOK       ! commit previous step
    LastTime = CurTime
  END IF

  !----------------------------------------------------------------------------
  ! 2. Loop over contact pairs
  !----------------------------------------------------------------------------
  DO ipair = 1, NoPairs

    WRITE( StrKey, '(A,I0)' ) 'Slave Boundary ', ipair
    SlaveBC = GetInteger( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) SlaveBC = GetInteger( Params, 'Slave Boundary', Found )
    IF ( .NOT. Found ) CALL Fatal( 'NTSContactSolver3D', 'Missing "Slave Boundary" in Solver block.' )

    WRITE( StrKey, '(A,I0)' ) 'Master Boundary ', ipair
    MasterBC = GetInteger( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) MasterBC = GetInteger( Params, 'Master Boundary', Found )
    IF ( .NOT. Found ) CALL Fatal( 'NTSContactSolver3D', 'Missing "Master Boundary" in Solver block.' )

    WRITE( StrKey, '(A,I0)' ) 'Penalty Stiffness ', ipair
    k_n = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) k_n = GetConstReal( Params, 'Penalty Stiffness', Found )
    IF ( .NOT. Found ) k_n = 1.0e5_dp

    WRITE( StrKey, '(A,I0)' ) 'Contact Xi Tolerance ', ipair
    XiTol = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) XiTol = GetConstReal( Params, 'Contact Xi Tolerance', Found )
    IF ( .NOT. Found ) XiTol = 0.02_dp

    ! Numerical tolerance for tangency (NOT a penetration-depth cutoff).
    WRITE( StrKey, '(A,I0)' ) 'Contact Activation Gap ', ipair
    GapTol = GetConstReal( Params, TRIM(StrKey), Found )
    IF ( .NOT. Found ) GapTol = GetConstReal( Params, 'Contact Activation Gap', Found )
    IF ( .NOT. Found ) GapTol = 1.0e-6_dp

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

    !--------------------------------------------------------------------------
    ! 3. Read slave nodes and master triangles from mesh.boundary.
    !    Phase 1 counts, phase 2 fills (and computes slave tributary areas and
    !    outward orientation of every master triangle).
    !--------------------------------------------------------------------------
    ALLOCATE( VisitedNode(nAll), NodeTrib(nAll) )
    VisitedNode = .FALSE.
    NodeTrib    = 0.0_dp
    nSlave      = 0
    nMasterTris = 0
    iS = 0
    iM = 0
    nFallback = 0
    SkipPair  = .FALSE.

    bFile = TRIM(Mesh % Name) // '/mesh.boundary'
    OPEN( NEWUNIT=bUnit, FILE=TRIM(bFile), STATUS='OLD', ACTION='READ', IOSTAT=ios )
    IF ( ios /= 0 ) CALL Fatal( 'NTSContactSolver3D', 'Could not open ' // TRIM(bFile) )

    DO Phase = 1, 2
      IF ( Phase == 2 ) THEN
        ALLOCATE( SlaveNodes(nSlave), MasterTris(3, nMasterTris), MasterSgn(nMasterTris) )
        REWIND( bUnit )
        VisitedNode = .FALSE.
      END IF

      DO
        READ( bUnit, *, IOSTAT=ios ) eId, bcId, p1, p2, eType
        IF ( ios /= 0 ) EXIT
        IF ( bcId /= SlaveBC .AND. bcId /= MasterBC ) CYCLE

        SELECT CASE ( eType )
        CASE ( 303 );  nNd = 3;  nCorner = 3
        CASE ( 306 );  nNd = 6;  nCorner = 3
        CASE ( 404 );  nNd = 4;  nCorner = 4
        CASE ( 408 );  nNd = 8;  nCorner = 4
        CASE ( 409 );  nNd = 9;  nCorner = 4
        CASE DEFAULT;  CYCLE
        END SELECT

        BACKSPACE( bUnit )
        READ( bUnit, *, IOSTAT=ios ) eId, bcId, p1, p2, eType, ( nn(k), k = 1, nNd )
        IF ( ios /= 0 ) CYCLE
        IF ( ANY( nn(1:nNd) < 1 ) .OR. ANY( nn(1:nNd) > nAll ) ) CYCLE

        IF ( bcId == SlaveBC ) THEN
          !--- slave face: tributary area (phase 2) and node list
          IF ( Phase == 2 ) THEN
            DO k = 1, nCorner
              pk = nn(k)
              Xc(1,k) = Mesh % Nodes % x(pk)
              Xc(2,k) = Mesh % Nodes % y(pk)
              Xc(3,k) = Mesh % Nodes % z(pk)
              IF ( DispPerm(pk) > 0 ) THEN
                Xc(1,k) = Xc(1,k) + DispVals( DOFs * (DispPerm(pk) - 1) + 1 )
                Xc(2,k) = Xc(2,k) + DispVals( DOFs * (DispPerm(pk) - 1) + 2 )
                Xc(3,k) = Xc(3,k) + DispVals( DOFs * (DispPerm(pk) - 1) + 3 )
              END IF
            END DO
            IF ( nCorner == 3 ) THEN
              dA = Xc(:,2) - Xc(:,1)
              dB = Xc(:,3) - Xc(:,1)
            ELSE
              dA = Xc(:,3) - Xc(:,1)      ! quad area = 0.5 |diag1 x diag2|
              dB = Xc(:,4) - Xc(:,2)
            END IF
            cr(1) = dA(2)*dB(3) - dA(3)*dB(2)
            cr(2) = dA(3)*dB(1) - dA(1)*dB(3)
            cr(3) = dA(1)*dB(2) - dA(2)*dB(1)
            Area = 0.5_dp * SQRT( SUM( cr*cr ) )
            ! Equal share per element node (exact for linear faces,
            ! approximate for quadratic faces)
            DO k = 1, nNd
              NodeTrib( nn(k) ) = NodeTrib( nn(k) ) + Area / REAL( nNd, dp )
            END DO
          END IF

          DO k = 1, nNd
            nTmp = nn(k)
            IF ( VisitedNode(nTmp) .OR. DispPerm(nTmp) <= 0 ) CYCLE
            VisitedNode(nTmp) = .TRUE.
            IF ( Phase == 1 ) THEN
              nSlave = nSlave + 1
            ELSE
              iS = iS + 1
              SlaveNodes(iS) = nTmp
            END IF
          END DO

        ELSE
          !--- master face: one triangle (tri) or two (quad split)
          nT = 1
          IF ( nCorner == 4 ) nT = 2
          IF ( Phase == 1 ) THEN
            nMasterTris = nMasterTris + nT
          ELSE
            DO it = 1, nT
              IF ( it == 1 ) THEN
                t1 = nn(1);  t2 = nn(2);  t3 = nn(3)
              ELSE
                t1 = nn(1);  t2 = nn(3);  t3 = nn(4)
              END IF
              iM = iM + 1
              MasterTris(1, iM) = t1
              MasterTris(2, iM) = t2
              MasterTris(3, iM) = t3

              ! Orient this triangle's normal OUTWARD from the master body using
              ! the parent (bulk) element.  e1 x e2 depends on node order, which
              ! is not consistent in mesh.boundary, so it cannot be trusted.
              OrientOK = .FALSE.
              par = p1
              IF ( par < 1 .OR. par > nBulk ) par = p2
              IF ( par >= 1 .AND. par <= nBulk ) THEN
                Elem => Mesh % Elements(par)
                nPar = Elem % TYPE % NumberOfNodes
                cen = 0.0_dp
                has1 = .FALSE.;  has2 = .FALSE.;  has3 = .FALSE.
                DO k = 1, nPar
                  pk = Elem % NodeIndexes(k)
                  cen(1) = cen(1) + Mesh % Nodes % x(pk)
                  cen(2) = cen(2) + Mesh % Nodes % y(pk)
                  cen(3) = cen(3) + Mesh % Nodes % z(pk)
                  IF ( pk == t1 ) has1 = .TRUE.
                  IF ( pk == t2 ) has2 = .TRUE.
                  IF ( pk == t3 ) has3 = .TRUE.
                END DO
                IF ( has1 .AND. has2 .AND. has3 ) THEN
                  cen = cen / REAL( nPar, dp )
                  Vt(1,1) = Mesh % Nodes % x(t1);  Vt(2,1) = Mesh % Nodes % y(t1);  Vt(3,1) = Mesh % Nodes % z(t1)
                  Vt(1,2) = Mesh % Nodes % x(t2);  Vt(2,2) = Mesh % Nodes % y(t2);  Vt(3,2) = Mesh % Nodes % z(t2)
                  Vt(1,3) = Mesh % Nodes % x(t3);  Vt(2,3) = Mesh % Nodes % y(t3);  Vt(3,3) = Mesh % Nodes % z(t3)
                  e1 = Vt(:,2) - Vt(:,1)
                  e2 = Vt(:,3) - Vt(:,1)
                  nv(1) = e1(2)*e2(3) - e1(3)*e2(2)
                  nv(2) = e1(3)*e2(1) - e1(1)*e2(3)
                  nv(3) = e1(1)*e2(2) - e1(2)*e2(1)
                  mid = ( Vt(:,1) + Vt(:,2) + Vt(:,3) ) / 3.0_dp
                  IF ( DOT_PRODUCT( nv, mid - cen ) < 0.0_dp ) THEN
                    MasterSgn(iM) = -1.0_dp
                  ELSE
                    MasterSgn(iM) =  1.0_dp
                  END IF
                  OrientOK = .TRUE.
                END IF
              END IF
              IF ( .NOT. OrientOK ) THEN
                nFallback = nFallback + 1
                MasterSgn(iM) = 1.0_dp
                IF ( FlipNormal ) MasterSgn(iM) = -1.0_dp
              END IF
            END DO
          END IF
        END IF
      END DO   ! read loop

      IF ( Phase == 1 .AND. ( nSlave == 0 .OR. nMasterTris == 0 ) ) THEN
        SkipPair = .TRUE.
        EXIT
      END IF
    END DO     ! Phase

    CLOSE( bUnit )
    DEALLOCATE( VisitedNode )

    IF ( SkipPair ) THEN
      CALL Warn( 'NTSContactSolver3D', 'Zero slave nodes or master triangles found in mesh.boundary.' )
      DEALLOCATE( NodeTrib )
      CYCLE
    END IF

    IF ( nFallback > 0 ) THEN
      WRITE( Message, '(A,I0,A)' ) 'Could not orient ', nFallback, &
          ' master triangles from parent elements; using Flip Master Normal.'
      CALL Warn( 'NTSContactSolver3D', Message )
    END IF

    ALLOCATE( SlM1(nSlave), SlM2(nSlave), SlM3(nSlave), SlGn(nSlave), &
              SlW(3,nSlave), SlN(3,nSlave), SlAct(nSlave) )

    !--------------------------------------------------------------------------
    ! 4a. Projection of every slave node onto the master triangles
    !--------------------------------------------------------------------------
    ActiveCount = 0
    nProj       = 0
    MinGap      = 1.0e30_dp
    MinGapAny   = 1.0e30_dp

    DO i = 1, nSlave
      nS = SlaveNodes(i)
      P(1) = Mesh % Nodes % x(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 1 )
      P(2) = Mesh % Nodes % y(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 2 )
      P(3) = Mesh % Nodes % z(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 3 )

      BestDist = 1.0e30_dp
      BestM1 = -1;  BestM2 = -1;  BestM3 = -1
      BestGn = 1.0e30_dp
      BestW  = 0.0_dp
      BestN  = 0.0_dp

      DO j = 1, nMasterTris
        IF ( DispPerm( MasterTris(1,j) ) <= 0 .OR. DispPerm( MasterTris(2,j) ) <= 0 .OR. &
             DispPerm( MasterTris(3,j) ) <= 0 ) CYCLE

        DO k = 1, 3
          pk = MasterTris(k, j)
          Vt(1,k) = Mesh % Nodes % x(pk) + DispVals( DOFs * (DispPerm(pk) - 1) + 1 )
          Vt(2,k) = Mesh % Nodes % y(pk) + DispVals( DOFs * (DispPerm(pk) - 1) + 2 )
          Vt(3,k) = Mesh % Nodes % z(pk) + DispVals( DOFs * (DispPerm(pk) - 1) + 3 )
        END DO

        e1 = Vt(:,2) - Vt(:,1)
        e2 = Vt(:,3) - Vt(:,1)
        nv(1) = e1(2)*e2(3) - e1(3)*e2(2)
        nv(2) = e1(3)*e2(1) - e1(1)*e2(3)
        nv(3) = e1(1)*e2(2) - e1(2)*e2(1)
        nlen = SQRT( SUM( nv*nv ) )
        IF ( nlen <= 1.0e-24_dp ) CYCLE
        nv = MasterSgn(j) * nv / nlen          ! outward unit normal

        ! Signed normal gap and in-plane projection of the slave point
        ap  = P - Vt(:,1)
        g_n = DOT_PRODUCT( ap, nv )
        aq  = ap - g_n * nv

        d00 = DOT_PRODUCT( e1, e1 )
        d01 = DOT_PRODUCT( e1, e2 )
        d11 = DOT_PRODUCT( e2, e2 )
        d20 = DOT_PRODUCT( aq, e1 )
        d21 = DOT_PRODUCT( aq, e2 )
        denom = d00 * d11 - d01 * d01
        IF ( ABS( denom ) <= 1.0e-30_dp ) CYCLE

        wv = ( d11 * d20 - d01 * d21 ) / denom
        ww = ( d00 * d21 - d01 * d20 ) / denom
        wu = 1.0_dp - wv - ww

        ! The node must project onto the triangle (small tolerance for shared
        ! edges).  Otherwise the gap would be measured along the normal of a
        ! triangle the node does not actually face.
        IF ( wu < -XiTol .OR. wv < -XiTol .OR. ww < -XiTol ) CYCLE

        wu = MAX( 0.0_dp, wu );  wv = MAX( 0.0_dp, wv );  ww = MAX( 0.0_dp, ww )
        ws = wu + wv + ww
        wu = wu / ws;  wv = wv / ws;  ww = ww / ws

        cr = wu * Vt(:,1) + wv * Vt(:,2) + ww * Vt(:,3)
        dist = SQRT( SUM( ( P - cr )**2 ) )

        IF ( dist < BestDist ) THEN
          BestDist = dist
          BestM1 = MasterTris(1,j)
          BestM2 = MasterTris(2,j)
          BestM3 = MasterTris(3,j)
          BestGn = g_n
          BestW(1) = wu;  BestW(2) = wv;  BestW(3) = ww
          BestN = nv
        END IF
      END DO

      SlM1(i) = BestM1
      SlM2(i) = BestM2
      SlM3(i) = BestM3
      SlGn(i) = BestGn
      SlW(:,i) = BestW
      SlN(:,i) = BestN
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

    !--------------------------------------------------------------------------
    ! 4b. Minimum active set: activate the closest projected nodes
    !--------------------------------------------------------------------------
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

    !--------------------------------------------------------------------------
    ! 4c. Output fields (reflect the iterate this call is linearised about)
    !--------------------------------------------------------------------------
    DO i = 1, nSlave
      nS = SlaveNodes(i)
      IF ( SlM1(i) > 0 ) GapVar % Values( nS ) = SlGn(i)
      IF ( SlAct(i) ) THEN
        Fn = -k_n * SlGn(i)
        ForceVar % Values( nS ) = Fn
        IF ( NodeTrib(nS) > 1.0e-30_dp ) LoadVar % Values( nS ) = Fn / NodeTrib(nS)
      END IF
    END DO

    !--------------------------------------------------------------------------
    ! 4d. Penalty assembly for every active slave node
    !--------------------------------------------------------------------------
    DO i = 1, nSlave
      IF ( .NOT. SlAct(i) ) CYCLE
      nS = SlaveNodes(i)
      IF ( SlGn(i) < MinGap ) MinGap = SlGn(i)

      N_vec(1) =  1.0_dp
      N_vec(2) = -SlW(1,i)
      N_vec(3) = -SlW(2,i)
      N_vec(4) = -SlW(3,i)

      GlobalNodes(1) = nS
      GlobalNodes(2) = SlM1(i)
      GlobalNodes(3) = SlM2(i)
      GlobalNodes(4) = SlM3(i)

      DO k = 1, 4
        DO a = 1, 3
          DoFIdx( 3*(k-1) + a ) = DOFs * ( DispPerm( GlobalNodes(k) ) - 1 ) + a
        END DO
      END DO

      ! The system is solved for TOTAL displacement u and K_c*u goes into the
      ! matrix, so the RHS must carry only the gap at zero displacement:
      !   g(u) = g_ref + n . sum(N_k u_k)   ->   K_c u = -k_n * g_ref * N n
      dotU = 0.0_dp
      DO k = 1, 4
        DO a = 1, 3
          dotU = dotU + N_vec(k) * SlN(a,i) * DispVals( DoFIdx( 3*(k-1) + a ) )
        END DO
      END DO
      g_ref = SlGn(i) - dotU

      DO k = 1, 4
        DO a = 1, 3
          f_c( 3*(k-1) + a ) = -k_n * g_ref * N_vec(k) * SlN(a,i)
        END DO
      END DO

      DO j = 1, 4
        DO k = 1, 4
          DO a = 1, 3
            DO b = 1, 3
              K_c( 3*(j-1) + a, 3*(k-1) + b ) = k_n * N_vec(j) * N_vec(k) * SlN(a,i) * SlN(b,i)
            END DO
          END DO
        END DO
      END DO

      DO j = 1, 12
        IF ( DoFIdx(j) < 1 .OR. DoFIdx(j) > StiffMatrix % NumberOfRows ) CYCLE
        ForceVector( DoFIdx(j) ) = ForceVector( DoFIdx(j) ) + f_c(j)
        DO k = 1, 12
          IF ( DoFIdx(k) < 1 .OR. DoFIdx(k) > StiffMatrix % NumberOfRows ) CYCLE
          CALL AddToMatrixElement( StiffMatrix, DoFIdx(j), DoFIdx(k), K_c(j, k) )
        END DO
      END DO
    END DO

    !--------------------------------------------------------------------------
    ! 4e. Coulomb friction: stick = tangential spring to the anchor point,
    !     slip = constant force mu*Fn opposing the slip, anchor dragged behind.
    !--------------------------------------------------------------------------
    IF ( Mu > 0.0_dp ) THEN
      nStick = 0
      nSlip  = 0
      DO i = 1, nSlave
        nS = SlaveNodes(i)
        IF ( .NOT. SlAct(i) ) THEN
          PAncOK(nS, ipair) = .FALSE.
          CYCLE
        END IF

        Fn = -k_n * SlGn(i)

        ! Default pending anchor: the current contact point (zero elastic slip)
        PAncN(1,nS,ipair) = SlM1(i)
        PAncN(2,nS,ipair) = SlM2(i)
        PAncN(3,nS,ipair) = SlM3(i)
        PAncW(:,nS,ipair) = SlW(:,i)
        PAncOK(nS,ipair)  = .TRUE.
        IF ( Fn <= 0.0_dp ) CYCLE            ! no normal force, no friction
        Flim = Mu * Fn
        fnrm = SlN(:,i)

        ! Anchor used this step: committed one if it exists, else current contact
        fa(1) = SlM1(i);  fa(2) = SlM2(i);  fa(3) = SlM3(i)
        fwa = SlW(:,i)
        IF ( CAncOK(nS,ipair) ) THEN
          IF ( ALL( CAncN(:,nS,ipair) > 0 ) ) THEN
            IF ( ALL( DispPerm( CAncN(:,nS,ipair) ) > 0 ) ) THEN
              fa  = CAncN(:,nS,ipair)
              fwa = CAncW(:,nS,ipair)
            END IF
          END IF
        END IF

        ! Current slave/anchor positions and the zero-displacement slave-anchor vector
        Pc(1) = Mesh % Nodes % x(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 1 )
        Pc(2) = Mesh % Nodes % y(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 2 )
        Pc(3) = Mesh % Nodes % z(nS) + DispVals( DOFs * (DispPerm(nS) - 1) + 3 )
        Xr(1) = Mesh % Nodes % x(nS)
        Xr(2) = Mesh % Nodes % y(nS)
        Xr(3) = Mesh % Nodes % z(nS)
        Xa = 0.0_dp
        DO k = 1, 3
          pk = fa(k)
          Xa(1) = Xa(1) + fwa(k) * ( Mesh % Nodes % x(pk) + DispVals( DOFs * (DispPerm(pk) - 1) + 1 ) )
          Xa(2) = Xa(2) + fwa(k) * ( Mesh % Nodes % y(pk) + DispVals( DOFs * (DispPerm(pk) - 1) + 2 ) )
          Xa(3) = Xa(3) + fwa(k) * ( Mesh % Nodes % z(pk) + DispVals( DOFs * (DispPerm(pk) - 1) + 3 ) )
          Xr(1) = Xr(1) - fwa(k) * Mesh % Nodes % x(pk)
          Xr(2) = Xr(2) - fwa(k) * Mesh % Nodes % y(pk)
          Xr(3) = Xr(3) - fwa(k) * Mesh % Nodes % z(pk)
        END DO
        dvc = Pc - Xa

        ! Tangential projector T = I - n n^T, elastic slip vector (current / reference)
        DO a = 1, 3
          DO b = 1, 3
            Tm(a,b) = -fnrm(a) * fnrm(b)
          END DO
          Tm(a,a) = Tm(a,a) + 1.0_dp
        END DO
        gtv = MATMUL( Tm, dvc )
        gtr = MATMUL( Tm, Xr )
        gtn = SQRT( SUM( gtv * gtv ) )

        IF ( k_t * gtn <= Flim ) THEN
          !--- STICK: K_f = k_t N N^T (x) T ; RHS carries the zero-displacement part
          nStick = nStick + 1
          Nf(1) = 1.0_dp
          Nf(2) = -fwa(1);  Nf(3) = -fwa(2);  Nf(4) = -fwa(3)
          FNode(1) = nS;  FNode(2) = fa(1);  FNode(3) = fa(2);  FNode(4) = fa(3)
          DO k = 1, 4
            DO a = 1, 3
              FDof( 3*(k-1) + a ) = DOFs * ( DispPerm(FNode(k)) - 1 ) + a
              Floc( 3*(k-1) + a ) = -k_t * Nf(k) * gtr(a)
            END DO
          END DO
          DO j = 1, 4
            DO k = 1, 4
              DO a = 1, 3
                DO b = 1, 3
                  Kloc( 3*(j-1) + a, 3*(k-1) + b ) = k_t * Nf(j) * Nf(k) * Tm(a,b)
                END DO
              END DO
            END DO
          END DO
          CALL AddLocal( 12, FDof, Kloc, Floc, .TRUE. )

          PAncN(:,nS,ipair) = fa
          PAncW(:,nS,ipair) = fwa
          Flim = k_t * gtn                 ! friction force carried (for output)
        ELSE
          !--- SLIP: constant force mu*Fn opposing the slip (no stiffness)
          nSlip = nSlip + 1
          that = gtv / gtn
          Nf(1) = 1.0_dp
          Nf(2) = -SlW(1,i);  Nf(3) = -SlW(2,i);  Nf(4) = -SlW(3,i)
          FNode(1) = nS;  FNode(2) = SlM1(i);  FNode(3) = SlM2(i);  FNode(4) = SlM3(i)
          DO k = 1, 4
            DO a = 1, 3
              FDof( 3*(k-1) + a ) = DOFs * ( DispPerm(FNode(k)) - 1 ) + a
              Floc( 3*(k-1) + a ) = -Flim * Nf(k) * that(a)
            END DO
          END DO
          CALL AddLocal( 12, FDof, Kloc, Floc, .FALSE. )

          ! Drag the anchor behind the slave: elastic slip = mu*Fn/k_t
          fxp = Pc - SlGn(i) * fnrm
          fxa = fxp - ( Flim / k_t ) * that
          CALL ProjectPoint3D( fxa, fB, fwB, fFound )
          IF ( fFound ) THEN
            PAncN(:,nS,ipair) = fB
            PAncW(:,nS,ipair) = fwB
          END IF
        END IF

        IF ( ASSOCIATED( FricVar ) .AND. NodeTrib(nS) > 1.0e-30_dp ) THEN
          FricVar % Values( nS ) = Flim / NodeTrib(nS)       ! friction traction
        END IF
      END DO

      WRITE( Message, '(A,I0,A,I0,A,I0,A)' ) 'Pair ', ipair, ' friction: ', nStick, &
          ' nodes sticking, ', nSlip, ' sliding.'
      CALL Info( 'NTSContactSolver3D', Message, Level=3 )
    END IF

    WRITE( Message, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES11.3)' ) 'Pair ', ipair, ': ', ActiveCount, &
        ' of ', nSlave, ' slave nodes in contact (', nProj, ' project onto master, ', nForced, &
        ' forced by Minimum Active Set); min signed gap = ', MinGapAny
    CALL Info( 'NTSContactSolver3D', Message, Level=3 )

    DEALLOCATE( SlaveNodes, MasterTris, MasterSgn, NodeTrib )
    DEALLOCATE( SlM1, SlM2, SlM3, SlGn, SlW, SlN, SlAct )

  END DO   ! ipair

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
      CALL Info( 'NTSContactSolver3D', Message, Level=4 )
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

  ! Nearest master triangle (current configuration) to an arbitrary point.
  ! Same rule as the slave search: the point must project onto the triangle.
  SUBROUTINE ProjectPoint3D( Pt, Bn, Bw, Ok )
    REAL(KIND=dp), INTENT(IN) :: Pt(3)
    INTEGER, INTENT(OUT) :: Bn(3)
    REAL(KIND=dp), INTENT(OUT) :: Bw(3)
    LOGICAL, INTENT(OUT) :: Ok
    INTEGER :: jj, kk, pj
    REAL(KIND=dp) :: V(3,3), ee1(3), ee2(3), nrm(3), aa(3), qq(3), cp(3)
    REAL(KIND=dp) :: nl, gg, a00, a01, a11, a20, a21, den, bu, bv, bw2, bs, dd, bd

    Bn = -1;  Bw = 0.0_dp;  Ok = .FALSE.
    bd = 1.0e30_dp
    DO jj = 1, nMasterTris
      IF ( DispPerm( MasterTris(1,jj) ) <= 0 .OR. DispPerm( MasterTris(2,jj) ) <= 0 .OR. &
           DispPerm( MasterTris(3,jj) ) <= 0 ) CYCLE
      DO kk = 1, 3
        pj = MasterTris(kk, jj)
        V(1,kk) = Mesh % Nodes % x(pj) + DispVals( DOFs * (DispPerm(pj) - 1) + 1 )
        V(2,kk) = Mesh % Nodes % y(pj) + DispVals( DOFs * (DispPerm(pj) - 1) + 2 )
        V(3,kk) = Mesh % Nodes % z(pj) + DispVals( DOFs * (DispPerm(pj) - 1) + 3 )
      END DO
      ee1 = V(:,2) - V(:,1)
      ee2 = V(:,3) - V(:,1)
      nrm(1) = ee1(2)*ee2(3) - ee1(3)*ee2(2)
      nrm(2) = ee1(3)*ee2(1) - ee1(1)*ee2(3)
      nrm(3) = ee1(1)*ee2(2) - ee1(2)*ee2(1)
      nl = SQRT( SUM( nrm*nrm ) )
      IF ( nl <= 1.0e-24_dp ) CYCLE
      nrm = nrm / nl
      aa = Pt - V(:,1)
      gg = DOT_PRODUCT( aa, nrm )
      qq = aa - gg * nrm
      a00 = DOT_PRODUCT( ee1, ee1 )
      a01 = DOT_PRODUCT( ee1, ee2 )
      a11 = DOT_PRODUCT( ee2, ee2 )
      a20 = DOT_PRODUCT( qq, ee1 )
      a21 = DOT_PRODUCT( qq, ee2 )
      den = a00 * a11 - a01 * a01
      IF ( ABS( den ) <= 1.0e-30_dp ) CYCLE
      bv  = ( a11 * a20 - a01 * a21 ) / den
      bw2 = ( a00 * a21 - a01 * a20 ) / den
      bu  = 1.0_dp - bv - bw2
      IF ( bu < -XiTol .OR. bv < -XiTol .OR. bw2 < -XiTol ) CYCLE
      bu = MAX( 0.0_dp, bu );  bv = MAX( 0.0_dp, bv );  bw2 = MAX( 0.0_dp, bw2 )
      bs = bu + bv + bw2
      bu = bu / bs;  bv = bv / bs;  bw2 = bw2 / bs
      cp = bu * V(:,1) + bv * V(:,2) + bw2 * V(:,3)
      dd = SQRT( SUM( ( Pt - cp )**2 ) )
      IF ( dd < bd ) THEN
        bd = dd
        Bn(1) = MasterTris(1,jj);  Bn(2) = MasterTris(2,jj);  Bn(3) = MasterTris(3,jj)
        Bw(1) = bu;  Bw(2) = bv;  Bw(3) = bw2
      END IF
    END DO
    Ok = ( Bn(1) > 0 )
  END SUBROUTINE ProjectPoint3D

END SUBROUTINE NTSContactSolver3D
