! In a temporary run directory, replay a normal simulation, then evaluate
! all KPP reaction fluxes at its observed times. The analysis is passive.
! Output is a native real(dp) stream for tools/reaction_budget.py.
program reaction_budget
  use mcm_Global, only: c, rconst
  use mechanism_indices, only: dp, nvar, nreact, ind_OH, ind_HO2, ind_MACR, ind_MVK, ind_CO, ind_C5H8, isopooh_ids
  use mcm_Function, only: fun
  use chemistry, only: mechanism_t, read_mechanism
  use experiment_data, only: experiment_t, read_experiment, set_environment
  use diagnostics, only: nmetrics
  use simulation, only: simulate
  implicit none
  type(experiment_t) :: chamber
  type(mechanism_t) :: model
  real(dp) :: rates(nreact), change(nvar), values(nmetrics), averages(nmetrics+nvar)
  real(dp) :: t, flag
  integer :: input, output, i

  call read_mechanism('model.nml',model)
  call read_experiment('experiment.nml',chamber)
  ! All variables are already integrated by the standard solver. Requesting
  ! them as extra output leaves the integration and its error norm unchanged.
  chamber%output_ids=[(i,i=1,nvar)]
  call simulate(chamber,model,averages,'state.csv')
  open(newunit=input,file='state.csv',status='old',action='read')
  read(input,*) ! column headings
  open(newunit=output,file='reactions.bin',status='replace',action='write',access='stream',form='unformatted')
  do i=1,size(chamber%forcing)
    associate(w=>chamber%forcing(i))
      read(input,*) t, flag, values, c(:nvar)
      if (abs(t-w%seconds)>1.e-7_dp .or. ((flag>0) .neqv. w%observed)) error stop 'Inconsistent reaction audit time'
      if (.not.w%observed) cycle
      call set_environment(chamber,model,w,i==1)
      call fun(c(:nvar),c(nvar+1:),rconst,change,rates)
      write(output) t, change([ind_OH,ind_HO2,ind_MACR,ind_MVK,ind_CO,ind_C5H8]), sum(change(isopooh_ids)), rates
    end associate
  end do
  close(input)
  close(output)
end program reaction_budget
