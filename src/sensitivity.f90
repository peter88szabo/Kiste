module sensitivity
  use mechanism_indices
  use chemistry, only: mechanism_t, dhp_shift, j_hpal
  use experiment_data, only: experiment_t
  use diagnostics, only: nmetrics, names, trace_ids
  use mcm_monitor, only: spc_names
  use simulation, only: simulate
  implicit none
  private
  public :: run_sensitivity
contains
  subroutine run_sensitivity(x,mech,base)
    ! All responses use the same observation times as the reference run.
    ! The two-sided 1% and 0.01 contrasts follow the Tier-2 definitions.
    type(experiment_t), intent(in) :: x
    type(mechanism_t), intent(in) :: mech
    real(dp), intent(in) :: base(:)
    type(mechanism_t) :: test
    type(experiment_t) :: wall_case
    real(dp) :: lo(size(base)), hi(size(base)), a, e, c0
    real(dp), allocatable :: trace_lo(:,:),trace_hi(:,:)
    integer :: u, i, series_unit
    character(2), parameter :: tag(2)=['C1','C4']
    real(dp), parameter :: walls(*)=[0._dp,0.30_dp,0.60_dp,1.20_dp,1.80_dp]

    ! Store only analysis times, so each perturbation can be evaluated at
    ! each instrument's actual sampling times, including gaps in the EDF.
    allocate(trace_lo(1+size(trace_ids),count(x%forcing%observed)))
    allocate(trace_hi,mold=trace_lo)
    open(newunit=series_unit,file='sensitivity_timeseries.csv',status='replace',action='write')
    write(series_unit,'(a,*(:,",",a))') 'kind,parameter,reference_input,trial_input,side,time_s', &
         (trim(names(trace_ids(i))),i=1,size(trace_ids))
    open(newunit=u,file='sensitivity.csv',status='replace',action='write')
    write(u,'(a)') 'kind,parameter,reference_input,low_input,high_input,metric,baseline_mean,low_mean,high_mean,response_pct'
    if (mech%pathway/='m0') then
      do i=1,2
        test=mech
        test%shift_scale(i)=0.99_dp
        call simulate(x,test,lo,trace=trace_lo)
        test%shift_scale(i)=1.01_dp
        call simulate(x,test,hi,trace=trace_hi)
        call record('rate_1pct','k16_'//tag(i),1._dp,.99_dp,1.01_dp,.true.)
        test%shift_scale(i)=2
        call trial('factor','k16_'//tag(i),1._dp,2._dp)
        test=mech
        test%keq_scale(i)=2
        call trial('factor','Keq_'//tag(i),1._dp,2._dp)
        test=mech
        test%arm(i)%hpald_j_scale=2*mech%arm(i)%hpald_j_scale
        call trial('factor','JHPALD_'//tag(i),1._dp,2._dp)
        test=mech
        test%arm(i)%hpald_oh_scale=2*mech%arm(i)%hpald_oh_scale
        call trial('factor','HPALD_OH_'//tag(i),1._dp,2._dp)
        if (mech%pathway=='mcm') cycle
        a=mech%arm(i)%alpha
        if (a>=0.01_dp .and. a<=0.99_dp) then
          test=mech
          test%arm(i)%alpha=a-.01_dp
          test%arm(i)%gamma=1-test%arm(i)%alpha
          call simulate(x,test,lo,trace=trace_lo)
          test%arm(i)%alpha=a+.01_dp
          test%arm(i)%gamma=1-test%arm(i)%alpha
          call simulate(x,test,hi,trace=trace_hi)
          call record('branch_1pp','alpha_'//tag(i),a,a-.01_dp,a+.01_dp,.true.)
        end if
        if (a<=.90_dp) then
          test=mech
          test%arm(i)%alpha=a+.1_dp
          test%arm(i)%gamma=1-test%arm(i)%alpha
          call trial('branch','alpha_'//tag(i),a,a+.1_dp)
        end if
        if (mech%pathway/='resolved') cycle
        test=mech
        c0=mech%arm(i)%capture_cm3_s
        test%arm(i)%capture_cm3_s=2*c0
        call trial('factor','capture_'//tag(i),1._dp,2._dp)
        test=mech
        c0=mech%arm(i)%hpald_from_alpha
        test%arm(i)%hpald_from_alpha=.9_dp*c0
        call trial('yield','HPALD_from_alpha_'//tag(i),c0,.9_dp*c0)
        e=mech%arm(i)%hpce_from_gamma
        call epoxide('off',0._dp)
        call epoxide('low',merge(.0001_dp,.01_dp,i==1))
        call epoxide('high',merge(.007_dp,.06_dp,i==1))
        if (i==1) call epoxide('figure_estimate',.0025_dp)
      end do
      call double_rates('diHPCARP_shift',dhp_shift)
      call double_rates('JHPALD',j_hpal)
    end if
    call double_rates('MVK_MACR_HC4_OH',secondary_rx)
    call double_rates('ISOPOOH_OH',isopooh_rx)
    call double_rates('IEPOX_OH',iepox_rx)
    call double_rates('later_carbonyl_OH',later_oh_rx)
    call double_rates('later_photolysis',later_photo_rx)
    call double_rates('HCHO_OH',hcho_oh_rx)
    wall_case=x
    do i=1,size(walls)
      wall_case%wall=walls(i)
      lo=base
      call simulate(wall_case,mech,hi,trace=trace_hi)
      call record('wall','HCHO_ppb_h',x%wall,x%wall,walls(i),.false.)
    end do
    close(u)
    close(series_unit)
  contains
    subroutine epoxide(suffix,value)
      character(*), intent(in) :: suffix
      real(dp), intent(in) :: value
      test=mech
      if (value+test%arm(i)%hpald_from_gamma>1) return
      test%arm(i)%hpce_from_gamma=value
      call trial('gamma5_'//suffix,'HPCE_from_gamma_'//tag(i),e,value)
    end subroutine

    subroutine double_rates(label,rx)
      character(*), intent(in) :: label
      integer, intent(in) :: rx(:)
      test=mech
      test%rate_scale(rx)=2
      call trial('factor',label,1._dp,2._dp)
    end subroutine

    subroutine trial(kind,label,start,finish)
      character(*), intent(in) :: kind,label
      real(dp), intent(in) :: start,finish
      lo=base
      call simulate(x,test,hi,trace=trace_hi)
      call record(kind,label,start,start,finish,.false.)
    end subroutine

    subroutine write_trace(kind,label,start,value,side,trace)
      character(*), intent(in) :: kind,label,side
      real(dp), intent(in) :: start,value,trace(:,:)
      integer :: j
      do j=1,size(trace,2)
        write(series_unit,'(a,",",a,2(",",es22.13e3),",",a,*(:,",",es22.13e3))') &
              kind,label,start,value,trim(side),trace(:,j)
      end do
    end subroutine

    subroutine record(kind,label,start,lower,upper,centred)
      character(*), intent(in) :: kind,label
      real(dp), intent(in) :: start, lower, upper
      logical, intent(in) :: centred
      integer :: j
      character(40) :: metric
      if (centred) call write_trace(kind,label,start,lower,'minus',trace_lo)
      call write_trace(kind,label,start,upper,merge('plus ','trial',centred),trace_hi)
      do j=1,size(base)
        if (j<=nmetrics) then
          metric=names(j)
        else
          metric='raw_'//spc_names(x%output_ids(j-nmetrics))
        end if
        write(u,'(a,",",a,3(",",es22.13e3),",",a,3(",",es22.13e3),",")',advance='no') &
          kind,label,start,lower,upper,trim(metric),base(j),lo(j),hi(j)
        if (base(j)/=0) then
          write(u,'(es22.13e3)') merge(50._dp,100._dp,centred)*(hi(j)-lo(j))/base(j)
        else
          write(u,'(a)') ''
        end if
      end do
      flush(u)
    end subroutine
  end subroutine
end module sensitivity
