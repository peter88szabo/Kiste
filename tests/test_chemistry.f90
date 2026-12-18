program test_chemistry
  use mechanism_indices
  use chemistry
  use peroxy_balance, only: stationary_fractions
  use chamber_physics
  use experiment_data
  use mcm_Global, only: c, rconst, temp
  use mcm_JacobianSP, only: lu_crow, lu_icol
  use constants_mcm, only: o2
  use diagnostics, only: observe, nmetrics
  implicit none
  type(mechanism_t) :: model
  type(experiment_t) :: x
  type(forcing_t) :: w
  real(dp) :: base(nreact), k(2), y(4), dhp, v(nmetrics), fractions(3)
  integer :: i
  w%field=0; w%field(:8)=[298._dp,1013.25_dp,2._dp,1.e-5_dp,.1_dp,.6_dp,42._dp,35._dp]
  w%field(9:)=-1; w%field(9)=.005_dp; w%field(15)=2.1e-6_dp
  w%seconds=0; w%illuminated=.true.; w%observed=.true.
  x%background=1; x%wall=0; x%hono=3.e9_dp; x%hold=.true.
  allocate(x%events(0))
  c=0
  ! Independent solution of the full 5x5 T, C, E, beta, Z system.
  call stationary_fractions([4._dp,2._dp,6._dp,3._dp],[1.5_dp,1._dp,2._dp,1.3_dp], &
       [.2_dp,.4_dp,1.1_dp],.6_dp,fractions)
  call check(maxval(abs(fractions-[.4903512425378315_dp,.3491600721921422_dp,.16048868527002635_dp])) &
       <1.e-14_dp,'stationary peroxy fractions')

  call load('mcm')
  call check(nreact==1959 .and. size(peroxy_ids)==117,'mechanism dimensions')
  k=rate16(); base=rconst
  call close_to(k(1),.10752558_dp,1.e-6_dp,'MCM k16 C1')
  call close_to(k(2),1.1776897_dp,1.e-6_dp,'MCM k16 C4')
  call check(all(base(1945:1952)==0) .and. all(base(1954:)==0),'MCM extra channels closed')
  call check(base(1953)==1,'background reactivity')
  dhp=6.5e-53_dp*298._dp**20.52_dp*exp(1669._dp/298)
  call load('novelli_mcm')
  call check(all(rconst(1557:1613)==base(1557:1613)),'Novelli retains York primary reactions')
  call close_to(rconst(1906),dhp,1.e-12_dp,'Novelli di-HPCARP')
  call close_to(sum(rconst(1638:1639)),2.1e-4_dp,1.e-12_dp,'photolysis')
  call close_to(rconst(1625),4.2e-6_dp,1.e-12_dp,'PACALD photolysis')
  call check(rconst(1616)==base(1616),'HVMK retains J20')

  call load('m0')
  call check(all(rconst(1557:1560)==0) .and. all(rconst(1564:1583)==0) .and. &
       all(rconst([1904,1905,1941])==0),'M0 removed reactions')
  call check(all(rconst(1561:1563)==base(1561:1563)),'M0 central channels retained')
  call close_to(rconst(1954),.14_dp*2.7e-11_dp*exp(390._dp/298),1.e-12_dp,'M0 Table S2')
  call load('m0_normalized')
  call close_to(sum(rconst(1954:1957)),sum(base(1557:1560)),1.e-12_dp,'M0 rate sum')
  call load('m1')
  call check(maxval(abs(rconst(forward)/o2*1.e12_dp-[.4_dp,.8_dp,.8_dp,.1_dp,.2_dp,.7_dp,.7_dp,.5_dp])) &
       <1.e-12_dp,'Caltech forward order')
  call close_to(rconst(1575),1.8e14_dp*exp(-8830._dp/298),1.e-12_dp,'Caltech reverse C1')
  call close_to(rconst(1579),1.7e14_dp*exp(-9054._dp/298),1.e-12_dp,'Caltech reverse C4')
  k=rate16()
  call close_to(k(1),.3632708821_dp,1.e-8_dp,'M1 k16 C1')
  call close_to(k(2),3.538327212_dp,1.e-8_dp,'M1 k16 C4')
  call load('m2')
  call check(all(rconst(1564:1579)==base(1564:1579)),'M2 York equilibrium')
  call check(all(rate16()==k),'M2 retains Caltech shifts')
  call close_to(rconst(1580)/k(1),.4_dp,1.e-12_dp,'M2 partition')
  call load('m3')
  call close_to(rconst(1581)/k(2),.75_dp,1.e-12_dp,'M3 partition')
  call load('tier2_branching')
  call check(all(rconst(1564:1579)==base(1564:1579)/5),'earlier Tier-2 exchange')
  call load('lim1')
  call check(model%name=='LIM1','LIM1 preset name')
  call check(maxval(abs(rconst(forward)/o2*1.e12_dp-[.5_dp*exp(-480._dp/298),.6_dp,.6_dp,.7_dp, &
       .4_dp,.7_dp,.7_dp,.5_dp*exp(-480._dp/298)]))<1.e-12_dp,'LIM1 Table S8 forward exchange')
  call check(maxval(abs(rconst(reverse)*exp([9028,10743,11322,9838,10254,11705,11569,9984]/298._dp) &
       /[5.7e13_dp,1.7e15_dp,1.7e15_dp,1.0e15_dp,6.1e14_dp,2.1e15_dp,2.1e15_dp,4.2e13_dp]-1)) &
       <1.e-12_dp,'LIM1 Table S8 reverse exchange')
  k=rate16()
  call close_to(k(1),.5207714011843757_dp,1.e-12_dp,'LIM1 Case I')
  call close_to(k(2),5.727854265588027_dp,1.e-12_dp,'LIM1 Case II')
  call check(all(rconst(1580:1581)==rconst(1904:1905)),'LIM1 HPALD and di-HPCARP')
  call check(all(rconst(1945:1952)==0),'LIM1 has no extra capture')
  call close_to(rconst(1906),dhp,1.e-12_dp,'LIM1 chamber di-HPCARP')
  call close_to(sum(rconst(1614:1615)),2.1e-4_dp,1.e-12_dp,'LIM1 chamber photolysis')
  call load('lim2')
  call check(model%name=='LIM2','LIM2 preset name')
  call check(all(rconst([1580,1581,1904,1905])==0),'no double counting of native shifts')
  k=rate16()
  call close_to(k(1),1.198045_dp,1.e-12_dp,'LIM2 Case I seven-path Eckart')
  call close_to(k(2),9.37_dp,1.e-12_dp,'LIM2 first-generation C4')
  call close_to(native_ratio(1),.005_dp,1.e-12_dp,'Case I Z/beta')
  call close_to(equilibrium_ratio(model%arm(1),1,310._dp),.005_dp*exp(1653._dp*(1._dp/298-1._dp/310)), &
       1.e-12_dp,'Case I assumed equilibrium slope')
  call close_to(native_ratio(2),.00972_dp,1.e-12_dp,'Case II Z/beta')
  call close_to(shift_rate(model%arm(2),2,310._dp),18.68_dp,1.e-12_dp,'SI interpolation node')
  call close_to(shift_rate(model%arm(2),2,320._dp),32.56_dp,1.e-12_dp,'SI upper limit')
  call close_to(shift_rate(model%arm(2),2,280._dp),3.14_dp,1.e-12_dp,'SI lower limit')
  do i=1,2
    y=product_yields(model%arm(i))
    call close_to(sum(y),1._dp,1.e-12_dp,'capture closure')
    call close_to(y(3),merge(.00003_dp,.0125_dp,i==1),1.e-12_dp,'HPCE per H shift')
    call close_to(y(2),merge(.14997_dp,.4875_dp,i==1),1.e-12_dp,'remaining di-HPCARP')
    call check(maxval(abs(rconst([1946,1948,1950,1957]+i)/(o2*model%arm(i)%capture_cm3_s)-y)) &
         <1.e-12_dp,'partial rates')
  end do
  model%arm(1)%hpald_from_alpha=.8_dp; model%arm(1)%hpald_from_gamma=.1_dp
  y=product_yields(model%arm(1))
  call close_to(y(1),.695_dp,1.e-12_dp,'optional HPALD')
  call close_to(y(4),.17_dp,1.e-12_dp,'unassigned fraction')
  call close_to(sum(y),1._dp,1.e-12_dp,'modified product closure')
  call load('lim2_rcc')
  k=rate16()
  call close_to(k(2),6.12_dp,1.e-12_dp,'RCC rate')
  call close_to(native_ratio(2),.00985_dp,1.e-12_dp,'RCC equilibrium')
  call load('lim2_ucc')
  k=rate16()
  call close_to(k(2),9.37_dp,1.e-12_dp,'UCC rate')
  call close_to(native_ratio(2),.00972_dp,1.e-12_dp,'UCC equilibrium')

  ! Instrument species mapping and exclusion of ISOPOOH from kOH.
  call load('lim2')
  c=0; c(ind_YBG)=1; c(ind_OH)=3.e6_dp; c(ind_HO2)=4.e8_dp
  c(ind_ISOPAO2)=1.e8_dp; c(ind_HMVKAO2)=2.e8_dp; c(ind_CH3O2)=5.e7_dp
  c(ind_ISOPBOOH)=3.e10_dp
  call sync_pool(c)
  call observe(model,rconst,v)
  call close_to(v(2),4.5e8_dp,1.e-12_dp,'HO2* signal')
  call close_to(v(3),3.03e8_dp,1.e-12_dp,'RO2* signal')
  call close_to(v(4),1+rconst(19)*4.e8_dp,1.e-12_dp,'ISOPOOH excluded from kOH')
  call check(v(6)>0,'ISOPOOH counted in product')
  call jacobian_test()
  call load('mcm')
  call check(all(rconst==base),'switching back restores York rates')
  print '(a)', 'Passed reaction, yield, instrument, RO2 and Jacobian checks.'
contains
  subroutine load(name)
    character(*), intent(in) :: name
    call read_mechanism('models/'//name//'.nml',model)
    call set_environment(x,model,w,.true.)
  end subroutine
  subroutine check(ok,what)
    logical, intent(in) :: ok
    character(*), intent(in) :: what
    if (.not.ok) error stop 'Failed: '//what
  end subroutine
  subroutine close_to(got,expected,tol,what)
    real(dp), intent(in) :: got,expected,tol
    character(*), intent(in) :: what
    if (abs(got-expected)>tol*abs(expected)) print *, what,got,expected
    call check(abs(got-expected)<=tol*abs(expected),what)
  end subroutine
  subroutine jacobian_test()
    real(dp) :: state(nvar),dir(nvar),f(nfix),rates(nreact),jp(lu_nonzero),calc(nvar),d(nvar),p(nvar),q(nvar)
    real(dp), parameter :: eps=1.e-4_dp
    integer :: r,s
    ! Synthetic, well-scaled coefficients exercise every edge, including
    ! those switched off for any one mechanism. Every RHS is quadratic at most.
    state=[(1._dp+mod(11*r,103)*.01_dp,r=1,nvar)]
    dir=[(sin(real(r,dp)),r=1,nvar)]
    rates=[(.05_dp+.0001_dp*mod(23*r,211),r=1,nreact)]
    call sync_pool(state)
    f=1
    call set_sources(x,model,w)
    source(ind_CH3O2)=.11_dp
    call sync_pool(source)
    call chamber_rhs(state,f,rates,d)
    call close_to(d(ind_RO2POOL),sum(d(peroxy_ids)),1.e-11_dp,'pool derivative')
    call check(all(d(constraint_ids)==0),'fixed derivative')
    call chamber_rhs(state+eps*dir,f,rates,p)
    call chamber_rhs(state-eps*dir,f,rates,q)
    call chamber_jacobian(state,f,rates,jp)
    calc=0
    do r=1,nvar
      do s=lu_crow(r),lu_crow(r+1)-1
        calc(r)=calc(r)+jp(s)*dir(lu_icol(s))
      end do
    end do
    call check(maxval(abs((p-q)/(2*eps)-calc)/max(1._dp,abs(calc)))<1.e-7_dp,'Jacobian vs directional difference')
    call check(all(calc(constraint_ids)==0),'fixed Jacobian rows')
  end subroutine
end program test_chemistry
