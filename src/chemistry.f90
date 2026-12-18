module chemistry
  ! The native MCM channels and the explicit allyl mechanism are alternatives.
  ! All concentrations are molecule cm^-3, all times are seconds.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mechanism_indices
  use mcm_Global, only: rconst, temp
  use constants_mcm, only: o2, j, j_macr_h, j_macr_hco
  use mcm_Rates, only: update_rconst
  implicit none
  private

  type, public :: branch
    character(16) :: shift='mcm', equilibrium='native'
    real(dp) :: k16_298_s=-1, alpha=0.5_dp, gamma=0.5_dp, capture_cm3_s=0
    real(dp) :: hpald_from_alpha=1, hpald_from_gamma=0, hpce_from_gamma=0
    real(dp) :: hpald_j_scale=1, hpald_oh_scale=1, hpce_loss_s=0
    real(dp) :: keq_298=0, dh_over_r_k=0
  end type

  type, public :: mechanism_t
    character(64) :: name=''
    character(16) :: pathway='mcm', exchange='mcm', hpcarp='mcm', photolysis='mcm'
    logical :: normalize_m0=.false.
    type(branch) :: arm(2)
    real(dp) :: shift_scale(2)=1, keq_scale(2)=1, rate_scale(nreact)=1
  end type

  ! Novelli Table 1 order. C1 = E, beta(trans), beta(cis), Z.
  ! C4 = Z, beta(cis), beta(trans), E. Forward rates already include [O2].
  integer, parameter, public :: forward(8)=[1566,1565,1564,1567,1571,1568,1569,1570]
  integer, parameter, public :: reverse(8)=[1574,1573,1572,1575,1579,1576,1577,1578]
  integer, parameter, public :: j_hpal(4)=[1614,1615,1638,1639], dhp_shift(2)=[1906,1911]
  integer, parameter, public :: z_ids(2)=[ind_CISOPAO2,ind_CISOPCO2], allyl_ids(2)=[ind_ZZOH1,ind_ZZOH4]
  integer, parameter :: z_ch(2)=[4,5], beta_ch(2)=[3,6]

  ! LIM2 Supplemental Material (2022), Case 2, tables including tunnelling.
  real(dp), parameter :: grid(7)=[280,290,295,298,305,310,320]
  real(dp), parameter :: rcc_shift(7)=[2.10_dp,3.82_dp,5.13_dp,6.12_dp,9.12_dp,12.10_dp,21.01_dp]
  real(dp), parameter :: ucc_shift(7)=[3.14_dp,5.82_dp,7.85_dp,9.37_dp,14.02_dp,18.68_dp,32.56_dp]
  real(dp), parameter :: rcc_eq(7)=1.e-3_dp*[7.61_dp,8.81_dp,9.45_dp,9.85_dp,10.81_dp,11.54_dp,13.07_dp]
  real(dp), parameter :: ucc_eq(7)=1.e-3_dp*[7.53_dp,8.70_dp,9.33_dp,9.72_dp,10.66_dp,11.37_dp,12.87_dp]

  public :: read_mechanism, apply_rates, shift_rate, equilibrium_ratio, product_yields, native_ratio, rate16
contains
  subroutine read_mechanism(file, mech)
    character(*), intent(in) :: file
    type(mechanism_t), intent(out) :: mech
    character(64) :: name
    character(16) :: pathway, exchange, hpcarp, photolysis
    character(256) :: error
    integer :: u, status
    logical :: normalize_m0
    namelist /mechanism/ name, pathway, exchange, hpcarp, photolysis, normalize_m0
    name=''; pathway=''; exchange=''; hpcarp=''; photolysis=''
    normalize_m0=.false.
    open(newunit=u,file=file,status='old',action='read')
    read(u,nml=mechanism,iostat=status,iomsg=error)
    if (status/=0) error stop 'Invalid mechanism file '//trim(file)//' '//trim(error)
    if (len_trim(name)==0) error stop 'Missing mechanism name'
    if (all(pathway/=[character(16)::'mcm','m0','branches','resolved'])) error stop 'Unknown pathway'
    if (all(exchange/=[character(16)::'mcm','lim1','caltech','mcm_div5'])) error stop 'Unknown O2 exchange model'
    if (hpcarp/='mcm' .and. hpcarp/='novelli') error stop 'Unknown di-HPCARP model'
    if (photolysis/='mcm' .and. photolysis/='novelli') error stop 'Unknown HPALD photolysis model'
    if (normalize_m0 .and. pathway/='m0') error stop 'normalize_m0 applies only to M0'
    mech%normalize_m0=normalize_m0
    mech%name=name
    mech%pathway=pathway
    mech%exchange=exchange
    mech%hpcarp=hpcarp
    mech%photolysis=photolysis
    if (pathway=='branches' .or. pathway=='resolved') then
      call read_branch(u,1,mech%arm(1),pathway)
      call read_branch(u,2,mech%arm(2),pathway)
    end if
    close(u)
  end subroutine

  subroutine read_branch(u, i, b, pathway)
    integer, intent(in) :: u, i
    character(*), intent(in) :: pathway
    type(branch), intent(out) :: b
    character(16) :: shift, equilibrium
    real(dp) :: k16_298_s, alpha, gamma, capture_cm3_s, hpald_from_alpha, hpald_from_gamma, hpce_from_gamma
    real(dp) :: hpald_j_scale, hpald_oh_scale, hpce_loss_s
    real(dp) :: hpald_alpha_cm3_s,hpce_cm3_s,keq_298,dh_over_r_k
    real(dp), parameter :: unset=-huge(1._dp)
    integer :: status
    character(256) :: error
    namelist /case_i/ shift,k16_298_s,equilibrium,keq_298,dh_over_r_k,alpha,gamma,capture_cm3_s,hpald_from_alpha, &
         hpald_from_gamma,hpce_from_gamma,hpald_j_scale,hpald_oh_scale,hpce_loss_s,hpald_alpha_cm3_s,hpce_cm3_s
    namelist /case_ii/ shift,k16_298_s,equilibrium,keq_298,dh_over_r_k,alpha,gamma,capture_cm3_s,hpald_from_alpha, &
         hpald_from_gamma,hpce_from_gamma,hpald_j_scale,hpald_oh_scale,hpce_loss_s,hpald_alpha_cm3_s,hpce_cm3_s
    shift=''; k16_298_s=unset; equilibrium='native'
    keq_298=unset; dh_over_r_k=unset
    alpha=unset; gamma=unset; capture_cm3_s=0
    hpald_from_alpha=unset; hpald_from_gamma=0; hpce_from_gamma=unset
    hpald_alpha_cm3_s=unset; hpce_cm3_s=unset
    hpald_j_scale=1; hpald_oh_scale=1; hpce_loss_s=0
    if (i==1) then
      read(u,nml=case_i,iostat=status,iomsg=error)
    else
      read(u,nml=case_ii,iostat=status,iomsg=error)
    end if
    if (status/=0) error stop 'Invalid case namelist '//trim(error)
    if (all(shift/=[character(16)::'mcm','caltech','lim1','constant','rcc','ucc'])) error stop 'Invalid 1,6-H profile'
    if (all(equilibrium/=[character(16)::'native','lim1','caltech','liu','vanthoff','rcc','ucc'])) error stop 'Invalid equilibrium profile'
    if (i==1 .and. (shift=='rcc' .or. shift=='ucc' .or. equilibrium=='rcc' .or. equilibrium=='ucc')) &
         error stop 'The LIM2 tables cover Case II only'
    if (i==2 .and. equilibrium=='liu') error stop 'The Liu equilibrium covers Case I only'
    if (.not.all(ieee_is_finite([k16_298_s,alpha,gamma,capture_cm3_s,hpald_from_alpha,hpald_from_gamma, &
         hpce_from_gamma,hpald_j_scale,hpald_oh_scale,hpce_loss_s,hpald_alpha_cm3_s,hpce_cm3_s,keq_298,dh_over_r_k]))) &
         error stop 'Non-finite model parameter'
    if (equilibrium=='vanthoff') then
      if (keq_298<=0) error stop 'vanthoff requires a positive keq_298'
      if (dh_over_r_k==unset) error stop 'Specify dh_over_r_k for vanthoff, or zero for constant K'
    else
      if (keq_298/=unset .or. dh_over_r_k/=unset) error stop 'keq_298 and dh_over_r_k require vanthoff'
      keq_298=0; dh_over_r_k=0
    end if
    if (alpha==unset .and. gamma==unset) error stop 'Supply alpha or gamma'
    if (alpha==unset) alpha=1-gamma
    if (gamma==unset) gamma=1-alpha
    if (min(alpha,gamma)<0 .or. max(alpha,gamma)>1 .or. abs(alpha+gamma-1)>1.e-12_dp) &
         error stop 'Require nonnegative alpha + gamma = 1'
    if (k16_298_s==unset) then
      if (shift=='constant') error stop 'A constant shift needs k16_298_s'
      k16_298_s=-1
    else if (k16_298_s<0) then
      error stop 'Invalid k16_298_s'
    end if
    if (min(hpald_j_scale,hpald_oh_scale,hpce_loss_s)<0) error stop 'Negative loss rate or multiplier'
    if (pathway=='resolved' .and. capture_cm3_s<=0) error stop 'Positive capture_cm3_s required'
    ! Optional partial rates refer to total allyl + O2, before branching.
    ! Convert once so sensitivity runs perturb a single, consistent yield.
    if (hpald_alpha_cm3_s/=unset) then
      if (hpald_from_alpha/=unset .or. hpald_alpha_cm3_s<0 .or. capture_cm3_s*alpha<=0) &
           error stop 'Use either hpald_from_alpha or a partial rate with positive alpha capture'
      hpald_from_alpha=hpald_alpha_cm3_s/(capture_cm3_s*alpha)
    end if
    if (hpce_cm3_s/=unset) then
      if (hpce_from_gamma/=unset .or. hpce_cm3_s<0 .or. capture_cm3_s*gamma<=0) &
           error stop 'Use either hpce_from_gamma or a partial rate with positive gamma capture'
      hpce_from_gamma=hpce_cm3_s/(capture_cm3_s*gamma)
    end if
    if (hpald_from_alpha==unset) hpald_from_alpha=1
    if (hpce_from_gamma==unset) hpce_from_gamma=0
    if (min(hpald_from_alpha,hpce_from_gamma,hpald_from_gamma)<0 .or. &
         max(hpald_from_alpha,hpce_from_gamma+hpald_from_gamma)>1+1.e-12_dp) error stop 'Invalid product yields'
    ! A decimal partial rate equal to the full alpha rate can divide
    ! to one ulp below unity. Do not assign a spurious residual flux.
    if (hpald_from_alpha>=1-8*epsilon(1._dp)) hpald_from_alpha=1
    hpald_from_gamma=min(1._dp,hpald_from_gamma)
    hpce_from_gamma=min(1-hpald_from_gamma,hpce_from_gamma)
    if (pathway=='branches' .and. (capture_cm3_s/=0 .or. hpce_from_gamma/=0 .or. hpald_from_alpha/=1 &
         .or. hpald_from_gamma/=0 .or. hpce_loss_s/=0)) error stop 'Use resolved pathway for explicit capture'
    b=branch(shift,equilibrium,k16_298_s,alpha,gamma,capture_cm3_s,hpald_from_alpha,hpald_from_gamma, &
         hpce_from_gamma,hpald_j_scale,hpald_oh_scale,hpce_loss_s,keq_298,dh_over_r_k)
  end subroutine

  real(dp) function interpolate(t,values) result(v)
    ! Piecewise Arrhenius interpolation. Do not extrapolate the SI tables.
    real(dp), intent(in) :: t, values(:)
    real(dp) :: w
    integer :: i
    if (t<grid(1) .or. t>grid(size(grid))) error stop 'LIM2 Case II requires 280 to 320 K'
    i=max(1,count(grid<t))
    w=(1/t-1/grid(i))/(1/grid(i+1)-1/grid(i))
    v=exp((1-w)*log(values(i))+w*log(values(i+1)))
  end function

  real(dp) function profile(shape,i,t) result(k)
    character(*), intent(in) :: shape
    integer, intent(in) :: i
    real(dp), intent(in) :: t
    select case(shape)
    case('rcc')
      k=interpolate(t,rcc_shift)
    case('ucc')
      k=interpolate(t,ucc_shift)
    case('lim1')  ! Peeters et al. (2014), equations 3a and 3b
      k=merge(3.56e10_dp,1.07e11_dp,i==1)*exp(-merge(8591,8174,i==1)/t + merge(1.027e8_dp,1.e8_dp,i==1)/t**3)
    case('caltech')  ! Novelli Tables S3-S5
      k=merge(5.e15_dp,2.2e9_dp,i==1)*exp(-merge(12200,7160,i==1)/t + 1.e8_dp/t**3)
    case('mcm')
      k=merge(8.14e9_dp,2.20e10_dp,i==1)*exp(-merge(8591,8174,i==1)/t + 1.e8_dp/t**3)
    case('constant')
      k=1
    case default
      error stop 'Invalid shift profile'
    end select
  end function

  real(dp) function shift_rate(b,i,t) result(k)
    type(branch), intent(in) :: b
    integer, intent(in) :: i
    real(dp), intent(in) :: t
    k=profile(b%shift,i,t)
    if (b%k16_298_s>=0) k=k*b%k16_298_s/profile(b%shift,i,298._dp)
  end function

  real(dp) function native_ratio(i) result(r)
    integer, intent(in) :: i
    integer :: z,b
    z=z_ch(i); b=beta_ch(i)
    r=rconst(forward(z))*rconst(reverse(b))/(rconst(forward(b))*rconst(reverse(z)))
  end function

  real(dp) function equilibrium_ratio(b,i,t) result(r)
    type(branch), intent(in) :: b
    integer, intent(in) :: i
    real(dp), intent(in) :: t
    select case(b%equilibrium)
    case('native')
      r=native_ratio(i)
    case('lim1')
      ! Hold the Table S8 Z/beta ratios while replacing the other exchange
      ! coefficients. Derived from the cis pairs 4/3 and 5/6 in apply_rates.
      if (i==1) then
        r=(0.7_dp/0.6_dp)*(1.7e15_dp/1.e15_dp)*exp((9838._dp-11322._dp)/t)
      else
        r=(0.4_dp/0.7_dp)*(2.1e15_dp/6.1e14_dp)*exp((10254._dp-11705._dp)/t)
      end if
    case('caltech')
      ! Same operation for the cis addition pairs in Novelli Table S3.
      if (i==1) then
        r=(0.1_dp/0.8_dp)*(2.2e15_dp/1.8e14_dp)*exp((8830._dp-10865._dp)/t)
      else
        r=(0.2_dp/0.7_dp)*(2.5e15_dp/1.7e14_dp)*exp((9054._dp-10890._dp)/t)
      end if
    case('liu')
      r=2.14_dp*exp(-1653._dp/t)
    case('vanthoff')
      ! K = [Z-delta]/[beta]. Enter Delta H/R in kelvin for beta -> Z.
      r=b%keq_298*exp(b%dh_over_r_k*(1._dp/298._dp-1._dp/t))
    case('rcc')
      r=interpolate(t,rcc_eq)
    case('ucc')
      r=interpolate(t,ucc_eq)
    case default
      error stop 'Invalid equilibrium profile'
    end select
  end function

  pure function product_yields(b) result(yield)
    type(branch), intent(in) :: b
    real(dp) :: yield(4)
    ! Per allyl captured, ordered HPALD, di-HPCARP, HPCE, unassigned.
    yield=[b%alpha*b%hpald_from_alpha + b%gamma*b%hpald_from_gamma, &
           b%gamma*((1-b%hpald_from_gamma)-b%hpce_from_gamma), &
           b%gamma*b%hpce_from_gamma, b%alpha*(1-b%hpald_from_alpha)]
  end function

  function rate16() result(k)
    real(dp) :: k(2)
    k=rconst(1580:1581)+rconst(1904:1905)+rconst(1945:1946)
  end function

  subroutine apply_rates(mech,background)
    type(mechanism_t), intent(in) :: mech
    real(dp), intent(in) :: background
    real(dp) :: k16, partial(4), ratio, jmacr
    integer :: i, z, beta, rx(4), first
    ! Caller sets T, air, water, O2 and all light channels before this call.
    call update_rconst()
    rconst(1953)=background
    if (mech%photolysis=='novelli') then
      ! Other compounds (e.g. HVMK) also use J20. Keep their York scaling.
      jmacr=j(j_macr_h)+j(j_macr_hco)
      rconst(j_hpal)=50*jmacr
      rconst([1625,1649])=2*jmacr
    end if
    if (mech%hpcarp=='novelli') rconst(dhp_shift)=6.5e-53_dp*temp**20.52_dp*exp(1669._dp/temp)
    select case(mech%exchange)
    case('lim1')
      ! Novelli et al. (2020), Table S8, LIM1 column in the printed order.
      ! The two outer addition channels share an activation temperature.
      rconst(forward)=[0.5_dp,0.6_dp,0.6_dp,0.7_dp,0.4_dp,0.7_dp,0.7_dp,0.5_dp]*1.e-12_dp*o2
      rconst(forward([1,8]))=rconst(forward([1,8]))*exp(-480._dp/temp)
      rconst(reverse)=[5.7e13_dp,1.7e15_dp,1.7e15_dp,1.0e15_dp,6.1e14_dp,2.1e15_dp,2.1e15_dp,4.2e13_dp] &
           *exp(-[9028,10743,11322,9838,10254,11705,11569,9984]/temp)
    case('mcm_div5')
      ! Keep the previous Tier-2 comparison reproducible at York precision.
      rconst(1564:1579)=rconst(1564:1579)/5
    case('caltech')
      rconst(forward)=[0.4_dp,0.8_dp,0.8_dp,0.1_dp,0.2_dp,0.7_dp,0.7_dp,0.5_dp]*1.e-12_dp*o2
      rconst(reverse)=[1.8e14_dp,2.2e15_dp,2.2e15_dp,1.8e14_dp,1.7e14_dp,2.5e15_dp,2.5e15_dp,2.1e14_dp] &
           *exp(-[8930,10355,10865,8830,9054,10890,11112,9400]/temp)
    end select
    if (mech%pathway=='m0') then
      ! Table S2's four printed fractions sum to 0.920. With the three
      ! retained minor channels this gives 1.004. An optional control
      ! normalizes the four fractions to their 0.916 York complement.
      rconst(1954:1957)=2.70e-11_dp*exp(390._dp/temp)*[0.14_dp,0.41_dp,0.09_dp,0.28_dp]
      if (mech%normalize_m0) rconst(1954:1957)=rconst(1954:1957)*sum(rconst(1557:1560))/sum(rconst(1954:1957))
      rconst(1557:1560)=0
      rconst(1564:1583)=0
      rconst([1904,1905,1941])=0
    else
      do i=1,2
        associate (b=>mech%arm(i))
          z=z_ch(i); beta=beta_ch(i)
          if (b%equilibrium/='native' .or. mech%keq_scale(i)/=1) then
            ! Keep capture and beta redissociation. Set just the reverse
            ! Z-delta rate by detailed balance, without forcing a steady state.
            ratio=equilibrium_ratio(b,i,temp)*mech%keq_scale(i)
            if (ratio<=0 .or. .not.ieee_is_finite(ratio)) error stop 'Invalid Z/beta equilibrium ratio'
            rconst(reverse(z))=rconst(forward(z))/rconst(forward(beta))*rconst(reverse(beta))/ratio
          end if
          select case(mech%pathway)
          case('mcm')
            rconst([1579+i,1903+i])=rconst([1579+i,1903+i])*mech%shift_scale(i)
          case('branches','resolved')
            k16=shift_rate(b,i,temp)*mech%shift_scale(i)
            if (mech%pathway=='branches') then
              rconst(1579+i)=k16*b%alpha
              rconst(1903+i)=k16*b%gamma
            else
              rconst([1579+i,1903+i])=0
              rconst(1944+i)=k16
              partial=b%capture_cm3_s*o2*product_yields(b)
              rx=[1946,1948,1950,1957]+i
              rconst(rx)=partial
            end if
          end select
          first=merge(1614,1638,i==1)
          rconst(first:first+1)=rconst(first:first+1)*b%hpald_j_scale
          rconst(first+4:first+6)=rconst(first+4:first+6)*b%hpald_oh_scale
        end associate
      end do
    end if
    rconst=rconst*mech%rate_scale
    if (any(rconst<0) .or. .not.all(ieee_is_finite(rconst))) error stop 'Invalid reaction coefficient'
  end subroutine
end module chemistry
