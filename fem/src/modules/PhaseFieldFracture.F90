!------------------------------------------------------------------------------
! PhaseFieldFracture.F90
! 2D Brittle Phase-Field Fracture Module for Elmer FEM with Reaction Force Export
!------------------------------------------------------------------------------

!==============================================================================
! SOLVER 1: 2D Degraded Elasticity + Nodal Reaction Force Computation
!==============================================================================
SUBROUTINE DegradedElasticity_init(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
  TYPE(ValueList_t), POINTER :: Params

  Params => GetSolverParams()
  CALL ListAddString(Params, 'Exported Variable 1', 'ReactionForce[ReactionForce:2]')
END SUBROUTINE DegradedElasticity_init

!------------------------------------------------------------------------------
SUBROUTINE DegradedElasticity(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  TYPE(Element_t), POINTER :: Element
  TYPE(Nodes_t) :: Nodes
  TYPE(ValueList_t), POINTER :: Material, Params
  TYPE(Variable_t), POINTER :: DamageVar, DispVar, ReactVar
  REAL(KIND=dp), POINTER :: DamageValues(:), DispValues(:), ReactValues(:)
  INTEGER, POINTER :: DamagePerm(:), DispPerm(:), ReactPerm(:)

  INTEGER :: t, n, nd, dim, Active, i, idx, d_idx
  REAL(KIND=dp) :: Norm, E0, nu, k_res, d_node(27), u_elem(54), f_int(54)
  LOGICAL :: Found, AllocationsDone = .FALSE., PlaneStress, HasDamage
  REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:)

  SAVE Nodes, STIFF, FORCE, AllocationsDone

  dim = CoordinateSystemDimension()
  IF (dim /= 2) THEN
    CALL Fatal('DegradedElasticity', 'Configured for 2D simulations only.')
  END IF

  Params => GetSolverParams()
  PlaneStress = GetLogical(Params, 'Plane Stress', Found)
  IF (.NOT. Found) PlaneStress = .FALSE.

  IF (.NOT. AllocationsDone) THEN
    n = Model % MaxElementNodes
    ALLOCATE(Nodes % x(n), Nodes % y(n), Nodes % z(n))
    ALLOCATE(STIFF(2*n, 2*n), FORCE(2*n))
    AllocationsDone = .TRUE.
  END IF

  DamageVar => VariableGet(Solver % Mesh % Variables, 'Damage')
  HasDamage = ASSOCIATED(DamageVar)
  IF (HasDamage) THEN
    DamageValues => DamageVar % Values
    DamagePerm => DamageVar % Perm
  END IF

  CALL DefaultInitialize()

  Active = GetNOFActive()
  DO t = 1, Active
    Element => GetActiveElement(t)
    n  = GetElementNOFNodes(Element)
    nd = GetElementNOFDOFs(Element)
    CALL GetElementNodes(Nodes, Element)

    Material => GetMaterial(Element)
    E0 = GetConstReal(Material, 'Youngs Modulus', Found)
    IF (.NOT. Found) CALL Fatal('DegradedElasticity', 'Material missing Youngs Modulus.')

    nu = GetConstReal(Material, 'Poisson Ratio', Found)
    IF (.NOT. Found) CALL Fatal('DegradedElasticity', 'Material missing Poisson Ratio.')

    k_res = GetConstReal(Material, 'Residual Stiffness', Found)
    IF (.NOT. Found) k_res = 1.0d-6

    d_node = 0.0d0
    IF (HasDamage) THEN
      DO i = 1, n
        d_node(i) = DamageValues(DamagePerm(Element % NodeIndexes(i)))
      END DO
    END IF

    CALL LocalElasticMatrix(STIFF, FORCE, Element, n, nd, Nodes, E0, nu, k_res, d_node, PlaneStress)
    CALL DefaultUpdateEquations(STIFF, FORCE, Element)
  END DO

  CALL DefaultFinishAssembly()
  CALL DefaultDirichletBCs()

  Norm = DefaultSolve()

  ! Compute Nodal Internal / Reaction Forces R = sum_e (K_e * u_e)
  DispVar => Solver % Variable
  DispValues => DispVar % Values
  DispPerm => DispVar % Perm

  ReactVar => VariableGet(Solver % Mesh % Variables, 'ReactionForce')
  IF (ASSOCIATED(ReactVar)) THEN
    ReactValues => ReactVar % Values
    ReactPerm => ReactVar % Perm
    ReactValues = 0.0d0

    DO t = 1, Active
      Element => GetActiveElement(t)
      n  = GetElementNOFNodes(Element)
      nd = GetElementNOFDOFs(Element)
      CALL GetElementNodes(Nodes, Element)

      Material => GetMaterial(Element)
      E0    = GetConstReal(Material, 'Youngs Modulus', Found)
      nu    = GetConstReal(Material, 'Poisson Ratio', Found)
      k_res = GetConstReal(Material, 'Residual Stiffness', Found)
      IF (.NOT. Found) k_res = 1.0d-6

      d_node = 0.0d0
      IF (HasDamage) THEN
        DO i = 1, n
          d_node(i) = DamageValues(DamagePerm(Element % NodeIndexes(i)))
        END DO
      END IF

      DO i = 1, nd
        d_idx = DispPerm(Element % NodeIndexes(i))
        u_elem(2*i - 1) = DispValues(2*(d_idx - 1) + 1)
        u_elem(2*i)     = DispValues(2*(d_idx - 1) + 2)
      END DO

      CALL LocalElasticMatrix(STIFF, FORCE, Element, n, nd, Nodes, E0, nu, k_res, d_node, PlaneStress)
      f_int(1:2*nd) = MATMUL(STIFF(1:2*nd, 1:2*nd), u_elem(1:2*nd))

      DO i = 1, nd
        idx = ReactPerm(Element % NodeIndexes(i))
        ReactValues(2*(idx - 1) + 1) = ReactValues(2*(idx - 1) + 1) + f_int(2*i - 1)
        ReactValues(2*(idx - 1) + 2) = ReactValues(2*(idx - 1) + 2) + f_int(2*i)
      END DO
    END DO
  END IF

CONTAINS

  SUBROUTINE LocalElasticMatrix(STIFF, FORCE, Element, n, nd, Nodes, E0, nu, k_res, d_node, PlaneStress)
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), E0, nu, k_res, d_node(:)
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, nd
    TYPE(Nodes_t) :: Nodes
    LOGICAL :: PlaneStress

    REAL(KIND=dp) :: Basis(nd), dBasisdx(nd,3), DetJ, Weight
    REAL(KIND=dp) :: d_gp, g_deg, C11, C12, C33
    REAL(KIND=dp) :: B(3, 2*nd), DB(3, 2*nd)
    TYPE(GaussIntegrationPoints_t) :: IP
    INTEGER :: t, p, q, col1, col2
    LOGICAL :: Stat

    STIFF = 0.0d0
    FORCE = 0.0d0
    IP = GaussPoints(Element)

    DO t = 1, IP % n
      Stat = ElementInfo(Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
                         DetJ, Basis, dBasisdx)
      Weight = IP % s(t) * DetJ

      d_gp = MAX(0.0d0, MIN(1.0d0, SUM(d_node(1:n) * Basis(1:n))))
      g_deg = (1.0d0 - d_gp)**2 + k_res

      IF (PlaneStress) THEN
        C11 = g_deg * E0 / (1.0d0 - nu**2)
        C12 = C11 * nu
        C33 = g_deg * E0 / (2.0d0 * (1.0d0 + nu))
      ELSE
        C11 = g_deg * E0 * (1.0d0 - nu) / ((1.0d0 + nu) * (1.0d0 - 2.0d0 * nu))
        C12 = g_deg * E0 * nu / ((1.0d0 + nu) * (1.0d0 - 2.0d0 * nu))
        C33 = g_deg * E0 / (2.0d0 * (1.0d0 + nu))
      END IF

      B = 0.0d0
      DO p = 1, nd
        col1 = 2 * p - 1
        col2 = 2 * p
        B(1, col1) = dBasisdx(p, 1)
        B(2, col2) = dBasisdx(p, 2)
        B(3, col1) = dBasisdx(p, 2)
        B(3, col2) = dBasisdx(p, 1)
      END DO

      DO q = 1, 2 * nd
        DB(1, q) = C11 * B(1, q) + C12 * B(2, q)
        DB(2, q) = C12 * B(1, q) + C11 * B(2, q)
        DB(3, q) = C33 * B(3, q)
      END DO

      STIFF(1:2*nd, 1:2*nd) = STIFF(1:2*nd, 1:2*nd) + &
          Weight * MATMUL(TRANSPOSE(B(1:3, 1:2*nd)), DB(1:3, 1:2*nd))
    END DO
  END SUBROUTINE LocalElasticMatrix

END SUBROUTINE DegradedElasticity


!==============================================================================
! SOLVER 2: Phase-Field Fracture Evolution (AT2 + Spectral History Field)
!==============================================================================
SUBROUTINE PhaseFieldFracture_init(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
  TYPE(ValueList_t), POINTER :: Params

  Params => GetSolverParams()
  CALL ListAddString(Params, 'Exported Variable 1', 'HistoryField')
  CALL ListAddString(Params, 'Exported Variable 2', 'TensileEnergy')
END SUBROUTINE PhaseFieldFracture_init

!------------------------------------------------------------------------------
SUBROUTINE PhaseFieldFracture(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  TYPE(Element_t), POINTER :: Element
  TYPE(Nodes_t) :: Nodes
  TYPE(ValueList_t), POINTER :: Material, Params
  TYPE(Variable_t), POINTER :: DispVar, HistVar, EnergyVar, DamageVar
  REAL(KIND=dp), POINTER :: DispValues(:), HistValues(:), EnergyValues(:), DamageValues(:)
  INTEGER, POINTER :: DispPerm(:), HistPerm(:), EnergyPerm(:), DamagePerm(:)

  INTEGER :: t, n, nd, dim, DOFs, Active, i, idx
  REAL(KIND=dp) :: Norm, E_mod, nu, lambda, mu, Gc, l0
  REAL(KIND=dp) :: Ux_node(27), Uy_node(27), H_node(27)
  LOGICAL :: Found, AllocationsDone = .FALSE., PlaneStress
  REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:)

  SAVE Nodes, STIFF, FORCE, AllocationsDone

  dim = CoordinateSystemDimension()
  IF (dim /= 2) THEN
    CALL Fatal('PhaseFieldFracture', 'Configured for 2D simulations only.')
  END IF

  Params => GetSolverParams()
  PlaneStress = GetLogical(Params, 'Plane Stress', Found)
  IF (.NOT. Found) PlaneStress = .FALSE.

  IF (.NOT. AllocationsDone) THEN
    n = Model % MaxElementNodes
    ALLOCATE(Nodes % x(n), Nodes % y(n), Nodes % z(n))
    ALLOCATE(STIFF(n, n), FORCE(n))
    AllocationsDone = .TRUE.
  END IF

  DamageVar => Solver % Variable
  DamageValues => DamageVar % Values
  DamagePerm => DamageVar % Perm

  DispVar => VariableGet(Solver % Mesh % Variables, 'Displacement')
  IF (.NOT. ASSOCIATED(DispVar)) THEN
    CALL Fatal('PhaseFieldFracture', 'Could not find Displacement variable.')
  END IF
  DispValues => DispVar % Values
  DispPerm => DispVar % Perm
  DOFs = DispVar % DOFs

  HistVar => VariableGet(Solver % Mesh % Variables, 'HistoryField')
  HistValues => HistVar % Values
  HistPerm => HistVar % Perm

  EnergyVar => VariableGet(Solver % Mesh % Variables, 'TensileEnergy')
  EnergyValues => EnergyVar % Values
  EnergyPerm => EnergyVar % Perm

  Active = GetNOFActive()
  DO t = 1, Active
    Element => GetActiveElement(t)
    n = GetElementNOFNodes(Element)
    CALL GetElementNodes(Nodes, Element)

    Material => GetMaterial(Element)
    E_mod = GetConstReal(Material, 'Youngs Modulus', Found)
    nu    = GetConstReal(Material, 'Poisson Ratio', Found)

    mu = E_mod / (2.0d0 * (1.0d0 + nu))
    IF (PlaneStress) THEN
      lambda = (E_mod * nu) / (1.0d0 - nu**2)
    ELSE
      lambda = (E_mod * nu) / ((1.0d0 + nu) * (1.0d0 - 2.0d0 * nu))
    END IF

    DO i = 1, n
      idx = DispPerm(Element % NodeIndexes(i))
      Ux_node(i) = DispValues(DOFs * (idx - 1) + 1)
      Uy_node(i) = DispValues(DOFs * (idx - 1) + 2)
    END DO

    CALL UpdateNodalHistory(Element, n, Nodes, Ux_node, Uy_node, lambda, mu, &
                            HistValues, HistPerm, EnergyValues, EnergyPerm)
  END DO

  CALL DefaultInitialize()

  DO t = 1, Active
    Element => GetActiveElement(t)
    n  = GetElementNOFNodes(Element)
    nd = GetElementNOFDOFs(Element)
    CALL GetElementNodes(Nodes, Element)

    Material => GetMaterial(Element)
    Gc = GetConstReal(Material, 'Fracture Toughness', Found)
    IF (.NOT. Found) CALL Fatal('PhaseFieldFracture', 'Material missing Fracture Toughness.')

    l0 = GetConstReal(Material, 'Phase Field Length Scale', Found)
    IF (.NOT. Found) CALL Fatal('PhaseFieldFracture', 'Material missing Phase Field Length Scale.')

    DO i = 1, n
      H_node(i) = HistValues(HistPerm(Element % NodeIndexes(i)))
    END DO

    CALL LocalMatrix(STIFF, FORCE, Element, n, nd, Nodes, Gc, l0, H_node)
    CALL DefaultUpdateEquations(STIFF, FORCE, Element)
  END DO

  CALL DefaultFinishAssembly()
  CALL DefaultDirichletBCs()

  Norm = DefaultSolve()

  DO i = 1, SIZE(DamageValues)
    IF (DamageValues(i) < 0.0d0) DamageValues(i) = 0.0d0
    IF (DamageValues(i) > 1.0d0) DamageValues(i) = 1.0d0
  END DO

CONTAINS

  SUBROUTINE UpdateNodalHistory(Element, n, Nodes, Ux, Uy, lambda, mu, &
                                HVals, HPerm, EVals, EPerm)
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
    TYPE(Nodes_t) :: Nodes
    REAL(KIND=dp) :: Ux(:), Uy(:), lambda, mu
    REAL(KIND=dp), POINTER :: HVals(:), EVals(:)
    INTEGER, POINTER :: HPerm(:), EPerm(:)

    REAL(KIND=dp) :: Basis(n), dBasisdx(n,3), DetJ, u_loc, v_loc, w_loc
    REAL(KIND=dp) :: eps_xx, eps_yy, eps_xy, tr_e, disc, e1, e2, tr_p, sq_p, psi_p
    INTEGER :: i, node_idx, h_idx
    LOGICAL :: Stat

    DO i = 1, n
      u_loc = Element % Type % NodeU(i)
      v_loc = Element % Type % NodeV(i)
      w_loc = 0.0d0

      Stat = ElementInfo(Element, Nodes, u_loc, v_loc, w_loc, DetJ, Basis, dBasisdx)

      eps_xx = SUM(Ux(1:n) * dBasisdx(1:n, 1))
      eps_yy = SUM(Uy(1:n) * dBasisdx(1:n, 2))
      eps_xy = 0.5d0 * (SUM(Ux(1:n) * dBasisdx(1:n, 2)) + SUM(Uy(1:n) * dBasisdx(1:n, 1)))

      tr_e = eps_xx + eps_yy
      disc = SQRT(MAX(0.0d0, (0.5d0 * (eps_xx - eps_yy))**2 + eps_xy**2))
      e1 = 0.5d0 * tr_e + disc
      e2 = 0.5d0 * tr_e - disc

      tr_p = MAX(0.0d0, tr_e)
      sq_p = MAX(0.0d0, e1)**2 + MAX(0.0d0, e2)**2

      psi_p = 0.5d0 * lambda * (tr_p**2) + mu * sq_p

      node_idx = Element % NodeIndexes(i)
      h_idx = HPerm(node_idx)
      EVals(EPerm(node_idx)) = psi_p
      IF (psi_p > HVals(h_idx)) THEN
        HVals(h_idx) = psi_p
      END IF
    END DO
  END SUBROUTINE UpdateNodalHistory

  SUBROUTINE LocalMatrix(STIFF, FORCE, Element, n, nd, Nodes, Gc, l0, H_node)
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), Gc, l0, H_node(:)
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, nd
    TYPE(Nodes_t) :: Nodes

    REAL(KIND=dp) :: Basis(nd), dBasisdx(nd,3), DetJ, Weight, H_gp, coeff
    TYPE(GaussIntegrationPoints_t) :: IP
    INTEGER :: t, p, q
    LOGICAL :: Stat

    STIFF = 0.0d0
    FORCE = 0.0d0
    IP = GaussPoints(Element)

    DO t = 1, IP % n
      Stat = ElementInfo(Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
                         DetJ, Basis, dBasisdx)
      Weight = IP % s(t) * DetJ
      H_gp = SUM(H_node(1:n) * Basis(1:n))

      coeff = (Gc / l0) + 2.0d0 * H_gp

      DO p = 1, nd
        FORCE(p) = FORCE(p) + Weight * (2.0d0 * H_gp) * Basis(p)
        DO q = 1, nd
          STIFF(p,q) = STIFF(p,q) + Weight * ( &
              coeff * Basis(p) * Basis(q) + &
              Gc * l0 * SUM(dBasisdx(p, 1:2) * dBasisdx(q, 1:2)) )
        END DO
      END DO
    END DO
  END SUBROUTINE LocalMatrix

END SUBROUTINE PhaseFieldFracture