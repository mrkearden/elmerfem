!------------------------------------------------------------------------------
! File: PhaseField3D.F90
! Compile: elmerf90 -O3 -o PhaseField3D.so PhaseField3D.F90
! Description: 3D AT2 Phase-Field Fracture Solver & Degraded Modulus Function
!              with Miehe Spectral Principal-Strain Tensile Split
!------------------------------------------------------------------------------

FUNCTION DegradedElasticity3D(Model, n, t) RESULT(E_eff)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  INTEGER :: n
  REAL(KIND=dp) :: t, E_eff

  TYPE(Variable_t), POINTER :: PhiVar
  TYPE(ValueList_t), POINTER :: Material
  REAL(KIND=dp) :: E0, k_res, phi_val
  LOGICAL :: Found

  Material => GetMaterial()
  E0 = GetConstReal(Material, 'Base Youngs Modulus', Found)
  IF (.NOT. Found) CALL Fatal('DegradedElasticity3D', 'Missing Base Youngs Modulus')

  k_res = GetConstReal(Material, 'Residual Stiffness', Found)
  IF (.NOT. Found) k_res = 1.0e-6_dp

  PhiVar => VariableGet(Model % Mesh % Variables, 'PhaseField')
  IF (ASSOCIATED(PhiVar)) THEN
    phi_val = PhiVar % Values(PhiVar % Perm(n))
    phi_val = MAX(0.0_dp, MIN(1.0_dp, phi_val))
  ELSE
    phi_val = 0.0_dp
  END IF

  E_eff = ((1.0_dp - phi_val)**2 + k_res) * E0
END FUNCTION DegradedElasticity3D


SUBROUTINE Eigenvalues3x3Sym(A, eig)
  USE DefUtils
  IMPLICIT NONE
  REAL(KIND=dp), INTENT(IN)  :: A(3,3)
  REAL(KIND=dp), INTENT(OUT) :: eig(3)
  REAL(KIND=dp) :: p1, q, p2, p, r, theta, B(3,3)

  p1 = A(1,2)**2 + A(1,3)**2 + A(2,3)**2
  IF (p1 <= 1.0e-30_dp) THEN
    eig(1) = A(1,1)
    eig(2) = A(2,2)
    eig(3) = A(3,3)
    RETURN
  END IF

  q  = (A(1,1) + A(2,2) + A(3,3)) / 3.0_dp
  p2 = (A(1,1) - q)**2 + (A(2,2) - q)**2 + (A(3,3) - q)**2 + 2.0_dp * p1
  p  = SQRT(p2 / 6.0_dp)

  B = A
  B(1,1) = B(1,1) - q
  B(2,2) = B(2,2) - q
  B(3,3) = B(3,3) - q
  B = B / p

  r = 0.5_dp * ( B(1,1)*(B(2,2)*B(3,3) - B(2,3)*B(3,2)) &
               - B(1,2)*(B(2,1)*B(3,3) - B(2,3)*B(3,1)) &
               + B(1,3)*(B(2,1)*B(3,2) - B(2,2)*B(3,1)) )

  IF (r <= -1.0_dp) THEN
    theta = PI / 3.0_dp
  ELSE IF (r >= 1.0_dp) THEN
    theta = 0.0_dp
  ELSE
    theta = ACOS(r) / 3.0_dp
  END IF

  eig(1) = q + 2.0_dp * p * COS(theta)
  eig(3) = q + 2.0_dp * p * COS(theta + (2.0_dp * PI / 3.0_dp))
  eig(2) = 3.0_dp * q - eig(1) - eig(3)
END SUBROUTINE Eigenvalues3x3Sym


SUBROUTINE PhaseField3D(Model, Solver, dt, Transient)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  TYPE(Element_t), POINTER :: Element
  TYPE(Nodes_t) :: Nodes
  TYPE(GaussIntegrationPoints_t) :: IP
  TYPE(ValueList_t), POINTER :: SolverParams, Material
  TYPE(Variable_t), POINTER :: DispVar, HistVar, PhiVar

  REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:), Basis(:), dBasisdx(:,:)
  REAL(KIND=dp), ALLOCATABLE :: ElemDisp(:,:), ElemHist(:), ElemPhi(:)
  REAL(KIND=dp) :: u, v, w, DetJ, Weight, Gc, l0, E0, nu, lambda, mu
  REAL(KIND=dp) :: eps(3,3), eig(3), tr_eps, tr_eps_pos, psi_pos
  REAL(KIND=dp) :: H_ip, H_old, Norm
  INTEGER :: t_el, n, nd, p, i, j, active, NoNodes
  LOGICAL :: Stat, Found, TensileSplit

  INTERFACE
    SUBROUTINE Eigenvalues3x3Sym(A, eig)
      USE DefUtils
      REAL(KIND=dp), INTENT(IN)  :: A(3,3)
      REAL(KIND=dp), INTENT(OUT) :: eig(3)
    END SUBROUTINE Eigenvalues3x3Sym
  END INTERFACE

  SAVE Nodes

  SolverParams => GetSolverParams()
  PhiVar => Solver % Variable
  DispVar => VariableGet(Model % Mesh % Variables, 'Displacement')
  IF (.NOT. ASSOCIATED(DispVar)) THEN
    CALL Fatal('PhaseField3D', 'Displacement variable not found. Run StressSolve first.')
  END IF

  HistVar => VariableGet(Model % Mesh % Variables, 'CrackHistory')
  TensileSplit = GetLogical(SolverParams, 'Tensile Strain Split', Found)
  IF (.NOT. Found) TensileSplit = .TRUE.

  n = Model % Mesh % MaxElementNodes
  ALLOCATE(STIFF(n,n), FORCE(n), Basis(n), dBasisdx(n,3), &
           ElemDisp(3,n), ElemHist(n), ElemPhi(n))

  CALL DefaultInitialize()

  active = GetNOFActive()
  DO t_el = 1, active
    Element => GetActiveElement(t_el)
    nd = GetElementNOFNodes(Element)
    CALL GetElementNodes(Nodes, Element)

    Material => GetMaterial(Element)
    Gc = GetConstReal(Material, 'Critical Fracture Energy', Found)
    l0 = GetConstReal(Material, 'Phase Field Length Scale', Found)
    E0 = GetConstReal(Material, 'Base Youngs Modulus', Found)
    nu = GetConstReal(Material, 'Poisson Ratio', Found)

    lambda = (E0 * nu) / ((1.0_dp + nu) * (1.0_dp - 2.0_dp * nu))
    mu     = E0 / (2.0_dp * (1.0_dp + nu))

    DO i = 1, nd
      NoNodes = Element % NodeIndexes(i)
      DO j = 1, 3
        ElemDisp(j,i) = DispVar % Values(3 * (DispVar % Perm(NoNodes) - 1) + j)
      END DO
      ElemPhi(i) = PhiVar % Values(PhiVar % Perm(NoNodes))
      IF (ASSOCIATED(HistVar)) THEN
        ElemHist(i) = HistVar % Values(HistVar % Perm(NoNodes))
      ELSE
        ElemHist(i) = 0.0_dp
      END IF
    END DO

    STIFF = 0.0_dp
    FORCE = 0.0_dp

    IP = GaussPoints(Element)
    DO p = 1, IP % n
      u = IP % u(p)
      v = IP % v(p)
      w = IP % w(p)
      Stat = ElementInfo(Element, Nodes, u, v, w, DetJ, Basis, dBasisdx)
      Weight = IP % s(p) * DetJ

      eps = 0.0_dp
      DO i = 1, nd
        eps(1,1) = eps(1,1) + dBasisdx(i,1) * ElemDisp(1,i)
        eps(2,2) = eps(2,2) + dBasisdx(i,2) * ElemDisp(2,i)
        eps(3,3) = eps(3,3) + dBasisdx(i,3) * ElemDisp(3,i)
        eps(1,2) = eps(1,2) + 0.5_dp * (dBasisdx(i,2)*ElemDisp(1,i) + dBasisdx(i,1)*ElemDisp(2,i))
        eps(1,3) = eps(1,3) + 0.5_dp * (dBasisdx(i,3)*ElemDisp(1,i) + dBasisdx(i,1)*ElemDisp(3,i))
        eps(2,3) = eps(2,3) + 0.5_dp * (dBasisdx(i,3)*ElemDisp(2,i) + dBasisdx(i,2)*ElemDisp(3,i))
      END DO
      eps(2,1) = eps(1,2)
      eps(3,1) = eps(1,3)
      eps(3,2) = eps(2,3)

      tr_eps = eps(1,1) + eps(2,2) + eps(3,3)
      IF (TensileSplit) THEN
        CALL Eigenvalues3x3Sym(eps, eig)
        tr_eps_pos = MAX(0.0_dp, tr_eps)
        psi_pos = 0.5_dp * lambda * (tr_eps_pos**2) + &
                  mu * ( MAX(0.0_dp, eig(1))**2 + &
                         MAX(0.0_dp, eig(2))**2 + &
                         MAX(0.0_dp, eig(3))**2 )
      ELSE
        psi_pos = 0.5_dp * lambda * (tr_eps**2) + mu * SUM(eps * eps)
      END IF

      H_old = SUM(Basis(1:nd) * ElemHist(1:nd))
      H_ip  = MAX(H_old, psi_pos)

      IF (ASSOCIATED(HistVar)) THEN
        DO i = 1, nd
          NoNodes = Element % NodeIndexes(i)
          IF (psi_pos > HistVar % Values(HistVar % Perm(NoNodes))) THEN
            HistVar % Values(HistVar % Perm(NoNodes)) = psi_pos
          END IF
        END DO
      END IF

      DO i = 1, nd
        FORCE(i) = FORCE(i) + Weight * 2.0_dp * H_ip * Basis(i)
        DO j = 1, nd
          STIFF(i,j) = STIFF(i,j) + Weight * ( &
            (Gc / l0 + 2.0_dp * H_ip) * Basis(i) * Basis(j) + &
            Gc * l0 * SUM(dBasisdx(i,1:3) * dBasisdx(j,1:3)) )
        END DO
      END DO
    END DO

    CALL DefaultUpdateEquations(STIFF, FORCE, Element)
  END DO

  CALL DefaultFinishAssembly()
  CALL DefaultDirichletBCs()
  Norm = DefaultSolve()

  DO i = 1, SIZE(PhiVar % Values)
    PhiVar % Values(i) = MAX(0.0_dp, MIN(1.0_dp, PhiVar % Values(i)))
  END DO

  DEALLOCATE(STIFF, FORCE, Basis, dBasisdx, ElemDisp, ElemHist, ElemPhi)
END SUBROUTINE PhaseField3D