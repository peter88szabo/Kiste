program kiste
  use iso_fortran_env, only: output_unit
  use mcm_Global, only: c,rconst
  use mcm_Parameters, only: dp,nvar,ind_RO2POOL
  use mcm_Monitor, only: spc_names
  use mechanism_indices, only: counter_ids
  use constants_mcm, only: o2
  use chemistry, only: mechanism_t, read_mechanism, rate16, native_ratio, product_yields, dhp_shift
  use experiment_data, only: experiment_t, forcing_t, read_experiment, set_environment
  use simulation, only: simulate
  use diagnostics, only: nmetrics
  use sensitivity, only: run_sensitivity
  implicit none
  character(2048) :: model_file, experiment_file
  type(mechanism_t) :: model
  type(experiment_t) :: chamber
  real(dp), allocatable :: means(:)
  integer :: u

  if (command_argument_count()<1 .or. command_argument_count()>2) &
       error stop 'Usage: kiste MODEL.nml [EXPERIMENT.nml]'
  call get_command_argument(1,model_file)
  if (model_file=='--list-species') then
    do u=1,nvar
      if (u/=ind_RO2POOL .and. all(counter_ids/=u)) write(output_unit,'(a)') trim(spc_names(u))
    end do
    stop
  end if
  call read_mechanism(trim(model_file),model)
  if (command_argument_count()==1) then
    call rates(output_unit)
  else
    call get_command_argument(2,experiment_file)
    call read_experiment(trim(experiment_file),chamber)
    allocate(means(nmetrics+size(chamber%output_ids)))
    open(newunit=u,file='reference_rates.csv',status='replace',action='write')
    call rates(u)
    close(u)
    call simulate(chamber,model,means,'timeseries.csv')
    if (chamber%sensitivities) call run_sensitivity(chamber,model,means)
  end if
contains
  subroutine rates(unit)
    ! Standard dry air. The time series separately reports rates at the
    ! actual chamber T, pressure and light level for every output point.
    integer, intent(in) :: unit
    type(forcing_t) :: w
    type(experiment_t) :: x
    integer, parameter :: temperatures(*)=[280,290,295,298,300,305,310,320]
    integer :: i,l
    real(dp) :: k(2),eq,y(4)
    c=0
    x%background=0; x%hono=0; x%hold=.true.
    w%field=0; w%field(2)=1013.25_dp; w%illuminated=.false.
    write(unit,'(a)') 'T_K,site,k16_s,Keq_Z_beta,k_capture_cm3_s,capture_s,HPALD_yield,diHPCARP_yield,'// &
         'HPCE_yield,unassigned_yield,kDHP_s,HPALD_cm3_s,diHPCARP_cm3_s,HPCE_cm3_s,HPCE_from_gamma'
    do l=1,size(temperatures)
      w%field(1)=temperatures(l)
      call set_environment(x,model,w,.true.)
      k=rate16()
      do i=1,2
        y=0; eq=0
        if (model%pathway/='m0') eq=native_ratio(i)
        if (model%pathway=='resolved') then
          y=product_yields(model%arm(i))
        else if (k(i)>0) then
          y(1:2)=rconst([1579+i,1903+i])/k(i)
        end if
        write(unit,'(i0,",",a,13(",",es18.9e3))') temperatures(l),merge("C1","C4",i==1),k(i),eq, &
             model%arm(i)%capture_cm3_s,model%arm(i)%capture_cm3_s*o2,y,rconst(dhp_shift(i)), &
             y(:3)*model%arm(i)%capture_cm3_s,model%arm(i)%hpce_from_gamma
      end do
    end do
  end subroutine
end program kiste
