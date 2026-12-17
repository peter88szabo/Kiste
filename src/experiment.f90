module experiment_data
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mcm_Parameters
  use mechanism_indices, only: counter_ids
  use mcm_Monitor, only: spc_names
  use mcm_Global, only: temp, c
  use constants_mcm, only: m, n2, o2, h2o, zenith, j, define_constants_mcm, j_no2, j_o3_o1d, j_h2o2, &
       j_hcho_h, j_hcho_h2, j_ch3cho, j_macr_h, j_macr_hco, j_mvk_co, j_mvk_c2h3, j_glyox_h2, &
       j_glyox_hcho, j_glyox_hco
  use chemistry, only: mechanism_t, apply_rates
  use chamber_physics, only: source,loss,fixed,sync_pool
  implicit none
  private
  real(dp), parameter :: boltzmann=1.380649e-23_dp, radians=acos(-1._dp)/180
  integer, parameter :: nfields=19, max_selected=nvar
  type, public :: injection
    integer :: id
    real(dp) :: start, duration, amount
  end type
  type, public :: forcing_t
    real(dp) :: seconds, field(nfields)
    logical :: illuminated, observed
  end type
  type, public :: experiment_t
    real(dp) :: background, hono, wall, spacing, rel_tol, abs_tol
    logical :: hold(4), sensitivities, all_species
    integer :: method
    type(forcing_t), allocatable :: forcing(:)
    type(injection), allocatable :: events(:)
    integer, allocatable :: output_ids(:)
  end type
  integer, parameter, public :: constraint_ids(4)=[ind_NO,ind_NO2,ind_O3,ind_HONO]
  public :: read_experiment, set_environment, set_sources, interpolate_forcing, species_id, air_density
contains
  integer function species_id(name) result(id)
    character(*), intent(in) :: name
    do id=1,nvar
      if (spc_names(id)==name .and. id/=ind_RO2POOL .and. all(counter_ids/=id)) return
    end do
    error stop 'Unknown or reserved species '//trim(name)
  end function

  subroutine read_experiment(file,x)
    character(*), intent(in) :: file
    type(experiment_t), intent(out) :: x
    character(1024) :: forcing_file, events_file
    character(32) :: species(max_selected), name
    character(512) :: error
    integer :: u, status, i, count_rows, flag, window, method, selected(max_selected), n
    real(dp) :: background_s, hono_cm3, hcho_ppb_h, forcing_step_s, rtol, atol
    logical :: hold_no, hold_no2, hold_o3, hold_hono, sensitivities, all_species
    namelist /experiment/ forcing_file, events_file, background_s, hono_cm3, hcho_ppb_h, forcing_step_s, &
         rtol, atol, hold_no, hold_no2, hold_o3, hold_hono, method, sensitivities, species, all_species
    forcing_file='forcing.dat'; events_file='events.dat'
    background_s=1; hono_cm3=3.1394e9_dp; hcho_ppb_h=0.30_dp; forcing_step_s=60
    rtol=1.e-5_dp; atol=0.01_dp; method=5
    hold_no=.true.; hold_no2=.true.; hold_o3=.true.; hold_hono=.true.
    sensitivities=.false.; all_species=.false.; species=''
    open(newunit=u,file=file,status='old',action='read')
    read(u,nml=experiment,iostat=status,iomsg=error)
    if (status/=0) error stop 'Invalid experiment '//trim(error)
    close(u)
    if (.not.all(ieee_is_finite([background_s,hono_cm3,hcho_ppb_h,forcing_step_s,rtol,atol]))) &
         error stop 'Non-finite experiment input'
    if (min(background_s,hono_cm3,hcho_ppb_h)<0 .or. min(forcing_step_s,rtol,atol)<=0) &
         error stop 'Invalid chamber settings'
    if (method<1 .or. method>6) error stop 'Invalid KPP solver method'
    x%background=background_s; x%hono=hono_cm3; x%wall=hcho_ppb_h
    x%spacing=forcing_step_s; x%rel_tol=rtol; x%abs_tol=atol; x%method=method
    x%hold=[hold_no,hold_no2,hold_o3,hold_hono]
    x%sensitivities=sensitivities; x%all_species=all_species
    n=0
    if (all_species) then
      do i=1,nvar
        if (i==ind_RO2POOL .or. any(counter_ids==i)) cycle
        n=n+1; selected(n)=i
      end do
    else
      do i=1,size(species)
        if (species(i)=='') cycle
        n=n+1; selected(n)=species_id(species(i))
        if (any(selected(:n-1)==selected(n))) error stop 'Duplicate selected species'
      end do
    end if
    x%output_ids=selected(:n)
    open(newunit=u,file=forcing_file,status='old',action='read')
    read(u,*) count_rows
    if (count_rows<2) error stop 'Need at least two forcing times'
    allocate(x%forcing(count_rows))
    do i=1,count_rows
      associate (w=>x%forcing(i))
        read(u,*) w%seconds,w%field,flag,window
        if (.not.all(ieee_is_finite([w%seconds,w%field]))) error stop 'Non-finite forcing'
        if (i>1) then
          if (w%seconds<=x%forcing(i-1)%seconds) error stop 'Forcing times must increase'
        end if
        if (w%field(1)<150 .or. w%field(1)>400 .or. w%field(2)<=0 .or. w%field(3)>100 .or. &
             any(w%field(3:8)<0) .or. w%field(8)>180) error stop 'Invalid temperature, pressure, mixing ratio, dilution or SZA'
        if (any(w%field(9:)<0 .and. w%field(9:)/=-1)) error stop 'Invalid photolysis frequency'
        if (min(flag,window)<0 .or. max(flag,window)>1) error stop 'Invalid forcing flag'
        w%illuminated=flag==1; w%observed=window==1
      end associate
    end do
    close(u)
    if (x%sensitivities .and. .not.any(x%forcing%observed)) error stop 'Sensitivity requires a measurement window'
    open(newunit=u,file=events_file,status='old',action='read')
    read(u,*) n
    if (n<0) error stop 'Invalid event count'
    allocate(x%events(n))
    do i=1,n
      associate(e=>x%events(i))
        read(u,*) name,e%start,e%duration,e%amount
        e%id=species_id(name)
        if (any(x%hold .and. constraint_ids==e%id)) error stop 'Cannot inject a constrained species '//trim(name)
        if (.not.all(ieee_is_finite([e%start,e%duration,e%amount])) .or. min(e%duration,e%amount)<0) &
             error stop 'Invalid dose or duration'
        if (e%start<x%forcing(1)%seconds .or. e%start+e%duration>x%forcing(count_rows)%seconds) &
             error stop 'Injection outside simulation interval'
      end associate
    end do
    close(u)
  end subroutine

  pure function interpolate_forcing(left,right,seconds) result(w)
    type(forcing_t), intent(in) :: left,right
    real(dp), intent(in) :: seconds
    type(forcing_t) :: w
    real(dp) :: f
    f=(seconds-left%seconds)/(right%seconds-left%seconds)
    w=left
    w%seconds=seconds
    w%field=left%field+f*(right%field-left%field)
    ! A -1 photolysis channel requests the scaled clear-sky value. Never
    ! interpolate the missing marker itself into a rate.
    where (left%field(9:)<0 .or. right%field(9:)<0) w%field(9:)=-1
  end function

  pure real(dp) function air_density(w) result(density)
    type(forcing_t), intent(in) :: w
    density=w%field(2)*1.e-4_dp/(boltzmann*w%field(1)) ! hPa to Pa, m^-3 to cm^-3
  end function

  subroutine set_environment(x,mech,w,initial)
    type(experiment_t), intent(in) :: x
    type(mechanism_t), intent(in) :: mech
    type(forcing_t), intent(in) :: w
    logical, intent(in) :: initial
    real(dp) :: constraints(4), light(11)
    integer :: i
    integer, parameter :: channels(11)=[j_no2,j_o3_o1d,j_h2o2,j_hcho_h,j_hcho_h2,j_ch3cho, &
         j_macr_h,j_mvk_co,j_glyox_h2,j_glyox_hcho,j_glyox_hco]
    temp=w%field(1); m=air_density(w); n2=0.78_dp*m; o2=0.21_dp*m; h2o=w%field(3)*0.01_dp*m
    zenith=min(w%field(8),89.5_dp)*radians
    fixed=.false.
    fixed(constraint_ids)=x%hold
    constraints=[w%field(5:7)*m*1.e-9_dp,x%hono]
    where (x%hold .or. initial) c(constraint_ids)=constraints
    c(ind_YBG)=1
    call define_constants_mcm()
    if (w%illuminated .and. w%field(8)<90) then
      light=w%field(9:)
      if (light(1)>=0) j=j*(light(1)/j(j_no2))
      do i=1,size(channels)
        if (light(i)>=0) j(channels(i))=light(i)
      end do
      ! MACR and MVK in the EDF are totals over the two near-equal MCM channels.
      if (light(7)>=0) j([j_macr_h,j_macr_hco])=light(7)/2
      if (light(8)>=0) j([j_mvk_co,j_mvk_c2h3])=light(8)/2
    else
      j=0
    end if
    call apply_rates(mech,x%background)
  end subroutine

  subroutine set_sources(x,mech,w)
    type(experiment_t), intent(in) :: x
    type(mechanism_t), intent(in) :: mech
    type(forcing_t), intent(in) :: w
    integer :: i
    loss=w%field(4)
    ! Cumulative production is reported as an equivalent mixing ratio.
    ! Density changes rescale it, but losses of formed products must not
    ! remove historical production from the integral.
    loss(counter_ids)=0
    loss([ind_HPCE1,ind_HPCE4])=w%field(4)+mech%arm%hpce_loss_s
    source=0
    source(ind_HCHO)=x%wall*(j(j_no2)/5.e-3_dp)*m*1.e-9_dp/3600
    do i=1,size(x%events)
      associate(e=>x%events(i))
        if (w%seconds>=e%start .and. w%seconds<e%start+e%duration) &
             source(e%id)=source(e%id)+e%amount*1.e-9_dp*m/e%duration
      end associate
    end do
    call sync_pool(source)
  end subroutine
end module experiment_data
