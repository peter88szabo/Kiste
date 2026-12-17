module simulation
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mcm_Parameters
  use mcm_Global, only: c, time, rtol, atol, rconst
  use mcm_Integrator, only: integrate
  use chemistry, only: mechanism_t
  use chamber_physics, only: sync_pool
  use experiment_data
  use diagnostics
  implicit none
  private
  public :: simulate
contains
  subroutine simulate(x,mech,means,output,trace)
    type(experiment_t), intent(in) :: x
    type(mechanism_t), intent(in) :: mech
    real(dp), intent(out) :: means(nmetrics+size(x%output_ids))
    character(*), optional, intent(in) :: output
    real(dp), optional, intent(out) :: trace(:,:)
    type(forcing_t) :: w,mid
    real(dp) :: v(nmetrics), density, t, finish, stop_at, rcntrl(20), rstatus(20), h, pool_before, drift, most_negative
    real(dp) :: rates298(nreact)
    integer :: i,l,u,nobs,icntrl(20),istatus(20),ierr,steps,last
    logical :: save
    save=present(output)
    last=size(x%forcing)
    if (.not.save) last=findloc(x%forcing%observed,.true.,dim=1,back=.true.)
    if (save) then
      open(newunit=u,file=output,status='replace',action='write')
      call write_header(u,x%output_ids)
    end if
    means=0; nobs=0; steps=0; drift=0; most_negative=0
    ! A 298 K diagnostic with bath species from the actual chamber.
    ! The common [O2] factor cancels from the stationary fractions.
    w=x%forcing(1); w%field(1)=298
    call set_environment(x,mech,w,.true.)
    rates298=rconst
    c=0; time=x%forcing(1)%seconds
    rtol=x%rel_tol; atol=x%abs_tol
    ! The forcings and event sources are constant within a segment.
    ! Update_RCONST inside KPP would erase the model-specific coefficients.
    icntrl=0; icntrl(1)=1; icntrl(3)=x%method; icntrl(15)=-1
    rcntrl=0; h=1.e-5_dp
    density=air_density(x%forcing(1))
    do i=1,last
      w=x%forcing(i)
      t=w%seconds
      call rescale(w)
      call set_environment(x,mech,w,i==1)
      call pulses(t)
      call observe(mech,rates298,v)
      if (.not.all(ieee_is_finite(v))) error stop 'Non-finite diagnostic'
      if (w%observed) then
        means(:nmetrics)=means(:nmetrics)+v
        means(nmetrics+1:)=means(nmetrics+1:)+c(x%output_ids)
        nobs=nobs+1
        if (present(trace)) trace(:,nobs)=[t,v(trace_ids)]
      end if
      if (save) write(u,'(*(es22.13e3,:,","))') t,merge(1._dp,0._dp,w%observed),v,c(x%output_ids)
      if (i==last) exit
      finish=x%forcing(i+1)%seconds
      do while (t<finish)
        stop_at=min(t+x%spacing,finish)
        do l=1,size(x%events)
          associate(e=>x%events(l))
            if (e%start>t) stop_at=min(stop_at,e%start)
            if (e%start+e%duration>t) stop_at=min(stop_at,e%start+e%duration)
          end associate
        end do
        if (stop_at<=t) error stop 'Forcing step is below machine resolution'
        mid=interpolate_forcing(w,x%forcing(i+1),(t+stop_at)*0.5_dp)
        call rescale(mid)
        call set_environment(x,mech,mid,.false.)
        call set_sources(x,mech,mid)
        time=t
        rcntrl(3)=min(h,stop_at-t)
        call integrate(t,stop_at,icntrl,rcntrl,istatus,rstatus,ierr)
        if (ierr<=0 .or. abs(rstatus(1)-stop_at)>1.e-6_dp .or. .not.all(ieee_is_finite(c))) then
          write(*,*) 'Failed interval, model, status',t,stop_at,mech%name,ierr
          error stop 'KPP integration failed'
        end if
        h=max(1.e-6_dp,rstatus(3))
        steps=steps+istatus(4)
        most_negative=min(most_negative,minval(c(:nvar)))
        if (most_negative < -1000*x%abs_tol) then
          write(*,*) 'Time, index, concentration',stop_at,minloc(c(:nvar)),most_negative
          error stop 'Significant negative concentration. Reduce solver tolerances.'
        end if
        pool_before=c(ind_RO2POOL)
        c(:nvar)=max(0._dp,c(:nvar))
        call sync_pool(c)
        drift=max(drift,abs(pool_before-c(ind_RO2POOL))/max(1._dp,c(ind_RO2POOL)))
        t=stop_at
        if (t<finish) call pulses(t)
      end do
    end do
    if (nobs>0) means=means/nobs
    if (save) then
      close(u)
      write(*,'(a,i0,a,i0,a,es12.3e3,a,es12.3e3)') trim(mech%name)//'  observations=', nobs, &
           '  accepted steps=',steps,'  max pool drift=',drift,'  minimum before clipping=',most_negative
    end if
  contains
    subroutine rescale(state)
      type(forcing_t), intent(in) :: state
      real(dp) :: new_density
      ! Changes in gas density alone must not change a tracer mixing ratio.
      new_density=air_density(state)
      c(:nvar)=c(:nvar)*(new_density/density)
      density=new_density
    end subroutine
    subroutine pulses(now)
      real(dp), intent(in) :: now
      integer :: e
      do e=1,size(x%events)
        associate(p=>x%events(e))
          if (p%duration==0 .and. now==p%start) c(p%id)=c(p%id)+p%amount*1.e-9_dp*density
        end associate
      end do
      call sync_pool(c)
    end subroutine
  end subroutine
end module simulation
