!------------------------------------------------------------------------------
! Frictionless node-to-surface penalty contact for solid elements with
! ElasticSolver AND A UMAT. In that formulation each linear solve is for the
! displacement INCREMENT, so the total displacement is accumulated here.
! Solver keywords:
!   Before Linsolve = "UMATContact" "UMATContact"
!   After Linsolve  = "UMATContact" "UMATContactUpdate"
!   Number of Contact Pairs   = Integer (default 1)
! Pair n uses the keywords below with " n" appended, e.g. "Contact Slave BC 2".
! Pair 1 may omit the number. Stiffness and search distance without a number
! are the defaults for all pairs.
!   Contact Slave BC          = Integer (boundary condition number)
!   Contact Master BC         = Integer
!   Contact Penalty Stiffness = Real    (force/length per slave node)
!   Contact Search Distance   = Real    (deepest penetration still detected)
! Requirements: Displace Mesh = False, no line search or relaxation, fixed
! or plain cutback timesteps (not step doubling), start from zero displacement.
! The contact side of a master face is the side the slave node started on.
!------------------------------------------------------------------------------
MODULE UMATContactState
  USE Types
  IMPLICIT NONE
  REAL(KIND=dp), ALLOCATABLE :: U(:), Ucommit(:)
  REAL(KIND=dp) :: Tcur = -HUGE(1.0_dp)
END MODULE UMATContactState

!------------------------------------------------------------------------------
FUNCTION UMATContactUpdate( Model, Solver, A, b, x, n, DOFs, Norm ) RESULT(stat)
  USE DefUtils
  USE UMATContactState
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  TYPE(Matrix_t), POINTER :: A
  INTEGER :: n, DOFs, stat
  REAL(KIND=dp) :: b(n), x(n), Norm

  stat = 0
  ! The stress and strain recovery solves call the hooks too: leave them alone
  IF ( Solver % Variable % DOFs /= 3 ) RETURN
  IF ( INDEX( Solver % Variable % Name, 'displacement' ) == 0 ) RETURN
  IF ( ALLOCATED(U) ) U(1:n) = U(1:n) + x(1:n)
END FUNCTION UMATContactUpdate

!------------------------------------------------------------------------------
FUNCTION UMATContact( Model, Solver, A, b, x, n, DOFs, Norm ) RESULT(stat)
  USE DefUtils
  USE UMATContactState
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  TYPE(Matrix_t), POINTER :: A
  INTEGER :: n, DOFs, stat
  REAL(KIND=dp) :: b(n), x(n), Norm

  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Element_t), POINTER :: Elem
  TYPE(ValueList_t), POINTER :: Params
  INTEGER, POINTER :: Perm(:)
  INTEGER :: SlaveBC, MasterBC, t, i, j, k, c, node_id, nTri, nActive, m, itri, sTag, mTag
  INTEGER :: Best(3), Dof(12)
  INTEGER, ALLOCATABLE :: Tri(:,:)
  LOGICAL, ALLOCATABLE :: IsSlave(:)
  REAL(KIND=dp), ALLOCATABLE :: Cen(:,:), Rad(:), P0(:,:,:), P(:,:,:)
  REAL(KIND=dp) :: kn, Search, xs(3), xs0(3), w(3), BestW(3), nv(3), BestN(3), n0(3), q(3)
  REAL(KIND=dp) :: g, BestG, Dist, BestDist, side, Bv(12), gRef, lo(3), hi(3), e1(3), e2(3), mv(3), area2
  LOGICAL :: Found
  INTEGER :: ipair, NoPairs
  INTEGER, PARAMETER :: Sub8(3,6) = RESHAPE( (/ 1,5,8, 5,2,6, 6,3,7, 7,4,8, 5,6,7, 5,7,8 /), (/3,6/) )

  stat = 0
  ! The stress and strain recovery solves call the hooks too: leave them alone
  IF ( Solver % Variable % DOFs /= 3 ) RETURN
  IF ( INDEX( Solver % Variable % Name, 'displacement' ) == 0 ) RETURN
  Mesh => Solver % Mesh
  Params => Solver % Values
  Perm => Solver % Variable % Perm

  IF ( .NOT. ALLOCATED(U) ) THEN
    ALLOCATE( U(n), Ucommit(n) )
    U = 0.0_dp; Ucommit = 0.0_dp
    Tcur = GetTime()
  ELSE IF ( GetTime() /= Tcur ) THEN
    IF ( GetTime() > Tcur ) THEN
      Ucommit = U           ! previous step accepted
    ELSE
      U = Ucommit           ! step rejected and retried with a smaller dt
    END IF
    Tcur = GetTime()
  END IF

  NoPairs = ListGetInteger( Params, 'Number of Contact Pairs', Found )
  IF ( .NOT. Found ) NoPairs = 1

  ALLOCATE( IsSlave(Mesh % NumberOfNodes), Tri(3, 6*Mesh % NumberOfBoundaryElements) )

  DO ipair = 1, NoPairs

  SlaveBC = ListGetInteger( Params, PairKey('Contact Slave BC'), Found )
  IF ( .NOT. Found .AND. ipair == 1 ) SlaveBC = ListGetInteger( Params, 'Contact Slave BC', Found )
  IF ( .NOT. Found ) CALL Fatal('UMATContact', 'Missing '//PairKey('Contact Slave BC'))
  MasterBC = ListGetInteger( Params, PairKey('Contact Master BC'), Found )
  IF ( .NOT. Found .AND. ipair == 1 ) MasterBC = ListGetInteger( Params, 'Contact Master BC', Found )
  IF ( .NOT. Found ) CALL Fatal('UMATContact', 'Missing '//PairKey('Contact Master BC'))
  kn = ListGetConstReal( Params, PairKey('Contact Penalty Stiffness'), Found )
  IF ( .NOT. Found ) kn = ListGetConstReal( Params, 'Contact Penalty Stiffness', Found )
  IF ( .NOT. Found ) CALL Fatal('UMATContact', 'Missing '//PairKey('Contact Penalty Stiffness'))
  Search = ListGetConstReal( Params, PairKey('Contact Search Distance'), Found )
  IF ( .NOT. Found ) Search = ListGetConstReal( Params, 'Contact Search Distance', Found )
  IF ( .NOT. Found ) Search = 5.0_dp
  sTag = Model % BCs(SlaveBC) % Tag
  mTag = Model % BCs(MasterBC) % Tag

  ! Master faces split into triangles; slave node flags
  IsSlave = .FALSE.
  nTri = 0
  DO t = 1, Mesh % NumberOfBoundaryElements
    Elem => Mesh % Elements( Mesh % NumberOfBulkElements + t )
    IF ( .NOT. ASSOCIATED(Elem % BoundaryInfo) ) CYCLE
    IF ( Elem % BoundaryInfo % Constraint == sTag ) IsSlave( Elem % NodeIndexes ) = .TRUE.
    IF ( Elem % BoundaryInfo % Constraint /= mTag ) CYCLE
    IF ( Elem % TYPE % ElementCode == 408 ) THEN
      ! use the mid-side nodes so that curved faces are followed closely
      DO i = 1, 6
        nTri = nTri + 1
        Tri(:,nTri) = Elem % NodeIndexes( Sub8(:,i) )
      END DO
    ELSE
      nTri = nTri + 1
      Tri(:,nTri) = Elem % NodeIndexes( (/1,2,3/) )
      IF ( Elem % TYPE % ElementCode / 100 == 4 ) THEN
        nTri = nTri + 1
        Tri(:,nTri) = Elem % NodeIndexes( (/1,3,4/) )
      END IF
    END IF
  END DO
  IF ( nTri == 0 .OR. .NOT. ANY(IsSlave) ) CALL Fatal('UMATContact', 'No master faces or slave nodes found')

  ALLOCATE( P0(3,3,nTri), P(3,3,nTri), Cen(3,nTri), Rad(nTri) )
  lo = HUGE(1.0_dp); hi = -HUGE(1.0_dp)
  DO t = 1, nTri
    DO i = 1, 3
      CALL Position( Tri(i,t), P0(:,i,t), P(:,i,t) )
      lo = MIN(lo, P(:,i,t)); hi = MAX(hi, P(:,i,t))
    END DO
    Cen(:,t) = SUM(P(:,:,t), DIM=2) / 3.0_dp
    Rad(t) = 0.0_dp
    DO i = 1, 3
      Rad(t) = MAX( Rad(t), SQRT(SUM((P(:,i,t)-Cen(:,t))**2)) )
    END DO
    Rad(t) = ( Rad(t) + Search )**2
  END DO
  lo = lo - Search; hi = hi + Search

  nActive = 0
  BestG = 0.0_dp
  gRef = 0.0_dp
  DO node_id = 1, Mesh % NumberOfNodes
    IF ( .NOT. IsSlave(node_id) ) CYCLE
    IF ( Perm(node_id) <= 0 ) CYCLE
    CALL Position( node_id, xs0, xs )
    IF ( ANY(xs < lo) .OR. ANY(xs > hi) ) CYCLE

    BestDist = HUGE(1.0_dp)
    Best = 0
    DO t = 1, nTri
      IF ( SUM((xs - Cen(:,t))**2) > Rad(t) ) CYCLE
      e1 = P(:,2,t) - P(:,1,t)
      e2 = P(:,3,t) - P(:,1,t)
      mv = Cross( e1, e2 )
      area2 = DOT_PRODUCT( mv, mv )
      IF ( area2 <= TINY(1.0_dp) ) CYCLE
      w(2) = DOT_PRODUCT( Cross( xs - P(:,1,t), e2 ), mv ) / area2
      w(3) = DOT_PRODUCT( Cross( e1, xs - P(:,1,t) ), mv ) / area2
      w(1) = 1.0_dp - w(2) - w(3)
      IF ( MINVAL(w) < -0.02_dp ) CYCLE
      nv = mv / SQRT(area2)
      q = MATMUL( P(:,:,t), w )
      Dist = ABS( DOT_PRODUCT( xs - q, nv ) )
      IF ( Dist >= BestDist ) CYCLE
      n0 = Cross( P0(:,2,t) - P0(:,1,t), P0(:,3,t) - P0(:,1,t) )
      side = SIGN( 1.0_dp, DOT_PRODUCT( xs0 - P0(:,1,t), n0 ) )
      g = side * DOT_PRODUCT( xs - q, nv )
      IF ( -g > Search ) CYCLE
      BestDist = Dist; BestG = g; Best = Tri(:,t); BestW = w; BestN = side * nv
    END DO

    IF ( Best(1) == 0 ) CYCLE
    IF ( BestG >= 0.0_dp ) CYCLE
    nActive = nActive + 1
    gRef = MIN( gRef, BestG )

    ! Bv = dg/du for slave node and three master nodes
    Bv(1:3) = BestN
    DO i = 1, 3
      Bv(3*i+1:3*i+3) = -BestW(i) * BestN
    END DO
    DO c = 1, 3
      Dof(c) = DOFs * ( Perm(node_id) - 1 ) + c
      DO i = 1, 3
        Dof(3*i+c) = DOFs * ( Perm(Best(i)) - 1 ) + c
      END DO
    END DO

    ! incremental (residual) form: K du = -kn g(u) B; du = 0 on Dirichlet dofs
    DO j = 1, 12
      IF ( IsFixedDof(Dof(j)) ) CYCLE
      b(Dof(j)) = b(Dof(j)) - kn * BestG * Bv(j)
      DO k = 1, 12
        IF ( .NOT. IsFixedDof(Dof(k)) ) &
            CALL AddToMatrixElement( A, Dof(j), Dof(k), kn * Bv(j) * Bv(k) )
      END DO
    END DO
  END DO

  WRITE( Message, '(A,I0,A,I0,A,ES11.3)' ) 'pair ', ipair, ': slave nodes in contact: ', &
      nActive, ', deepest gap ', gRef
  CALL Info( 'UMATContact', Message, Level=4 )

  DEALLOCATE( P0, P, Cen, Rad )
  END DO   ! ipair

  IF ( A % FORMAT == MATRIX_LIST ) CALL List_ToCRSMatrix( A )

CONTAINS

  FUNCTION PairKey( base ) RESULT( key )
    CHARACTER(LEN=*) :: base
    CHARACTER(LEN=:), ALLOCATABLE :: key
    CHARACTER(LEN=16) :: num
    WRITE( num, '(I0)' ) ipair
    key = base // ' ' // TRIM(num)
  END FUNCTION PairKey

  LOGICAL FUNCTION IsFixedDof( dof_id )
    INTEGER :: dof_id
    IsFixedDof = .FALSE.
    IF ( ALLOCATED(A % ConstrainedDOF) ) IsFixedDof = A % ConstrainedDOF(dof_id)
  END FUNCTION IsFixedDof

  SUBROUTINE Position( id, r0, r )
    INTEGER :: id, off
    REAL(KIND=dp) :: r0(3), r(3)
    r0(1) = Mesh % Nodes % x(id)
    r0(2) = Mesh % Nodes % y(id)
    r0(3) = Mesh % Nodes % z(id)
    r = r0
    IF ( Perm(id) > 0 ) THEN
      off = DOFs * ( Perm(id) - 1 )
      r = r0 + U(off+1:off+3)
    END IF
  END SUBROUTINE Position

  FUNCTION Cross( a1, a2 ) RESULT( r )
    REAL(KIND=dp) :: a1(3), a2(3), r(3)
    r(1) = a1(2)*a2(3) - a1(3)*a2(2)
    r(2) = a1(3)*a2(1) - a1(1)*a2(3)
    r(3) = a1(1)*a2(2) - a1(2)*a2(1)
  END FUNCTION Cross

END FUNCTION UMATContact
