! This driver is compiled twice. One executable uses only the unchanged
! original KPP sources, the second uses the chamber kernel with MCM selected.
program reference
  use mcm_Global, only: c,temp,rconst
  use mcm_Parameters
  use mcm_Monitor, only: spc_names
  use mcm_Function, only: fun
  use constants_mcm, only: m, h2o, o2, n2, zenith, define_constants_mcm
#ifdef KISTE
  use chemistry, only: mechanism_t, read_mechanism, apply_rates
  use chamber_physics, only: sync_pool
#else
  use mcm_Rates, only: update_rconst
#endif
  implicit none
  real(dp) :: fix(nfix), vdot(nvar), flux(nreact)
  integer :: i,l,jj,code
#ifdef KISTE
  type(mechanism_t) :: mech
  call read_mechanism('models/mcm.nml',mech)
#endif
  do l=1,3
    temp=260+20*l
    m=2.24e19_dp+1.e18_dp*l
    h2o=m*.01_dp*l; o2=m*.21_dp; n2=m*.78_dp
    zenith=.41_dp*l
    fix=1; c=0; rconst=0
    do i=1,nvar
      ! Concentrations depend on the name, not on KPP's species ordering.
      code=23*l
      do jj=1,len_trim(spc_names(i))
        code=mod(193*code+iachar(spc_names(i)(jj:jj)),100003)
      end do
      c(i)=10._dp**(3._dp+mod(code,707)/100._dp)
    end do
#ifdef KISTE
    call sync_pool(c)
    call define_constants_mcm()
    call apply_rates(mech,0._dp)
#else
    call update_rconst()
#endif
    call fun(c(:nvar),fix,rconst,vdot,flux)
    do i=1,1944
      write(*,'(i0,",R",i0,",",es25.16e3)') l,i,flux(i)
    end do
    do i=1,nvar
      write(*,'(i0,",S",a,",",es25.16e3)') l,trim(spc_names(i)),vdot(i)
    end do
  end do
end program reference
