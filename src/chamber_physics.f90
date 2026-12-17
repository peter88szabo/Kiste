module chamber_physics
  ! Constant forcing per integration interval. These terms act at every
  ! Rosenbrock stage. Clamping a concentration also zeroes its Jacobian row.
  use mechanism_indices, only: dp,nvar,nfix,nreact,lu_nonzero,ind_RO2POOL,peroxy_ids
  use mcm_Function, only: fun
  use mcm_Jacobian, only: jac_sp
  use mcm_JacobianSP, only: lu_diag, lu_crow
  implicit none
  private
  real(dp), public, save :: source(nvar)=0, loss(nvar)=0
  logical, public, save :: fixed(nvar)=.false.
  public :: chamber_rhs, chamber_jacobian, sync_pool
contains
  subroutine sync_pool(y)
    real(dp), intent(inout) :: y(:)
    y(ind_RO2POOL)=sum(y(peroxy_ids))
  end subroutine

  subroutine chamber_rhs(y,f,k,dydt)
    real(dp) :: y(nvar),f(nfix),k(nreact),dydt(nvar)
    call fun(y,f,k,dydt)
    dydt=dydt+source-loss*y
    where (fixed) dydt=0
  end subroutine

  subroutine chamber_jacobian(y,f,k,jv)
    real(dp) :: y(nvar),f(nfix),k(nreact),jv(lu_nonzero)
    integer :: i
    call jac_sp(y,f,k,jv)
    do i=1,nvar
      if (fixed(i)) then
        jv(lu_crow(i):lu_crow(i+1)-1)=0
      else
        jv(lu_diag(i))=jv(lu_diag(i))-loss(i)
      end if
    end do
  end subroutine
end module chamber_physics
