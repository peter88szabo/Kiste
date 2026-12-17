module peroxy_balance
  ! Diagnostic only. Solve both five-species steady-state systems at the
  ! instantaneous bath concentrations. These fractions do not feed back
  ! into the time-dependent KPP equations.
  use mcm_Parameters, only: dp,nreact,ind_NO,ind_NO3,ind_HO2,ind_RO2POOL
  use chemistry, only: forward, reverse
  implicit none
  private
  public :: steady_bulk, stationary_fractions
contains
  pure subroutine stationary_fractions(kf,kr,sink,cis,fraction)
    ! Order the four exchange channels E/T, beta/T, beta/C, Z/C.
    ! Return E, beta and Z fractions for an arbitrary unit adduct source.
    ! Eliminate the E and Z concentrations from the T and C balances,
    ! then solve the remaining scalar balance for beta.
    real(dp), intent(in) :: kf(4),kr(4),sink(3),cis
    real(dp), intent(out) :: fraction(3)
    real(dp) :: outer(2),through(2),adduct(2),src(2),beta
    src=[1-cis,cis]
    outer=kf([1,4])/(kr([1,4])+sink([1,3]))
    through=kf(2:3)+outer*sink([1,3])
    beta=sum(src*kf(2:3)/through)/(sink(2)+sum(kr(2:3)*outer*sink([1,3])/through))
    adduct=(src+kr(2:3)*beta)/through
    fraction=[adduct(1)*outer(1), beta, adduct(2)*outer(2)]
    fraction=fraction/sum(fraction)
  end subroutine

  pure subroutine steady_bulk(k,bath,fz,bulk)
    ! Novelli Table 2 weighting by OH addition to C1 and C4. The central
    ! channels have zero contribution. Every isomer has its own losses.
    real(dp), intent(in) :: k(nreact),bath(:)
    real(dp), intent(out) :: fz(2),bulk
    real(dp) :: no,ho2,no3,ro2,loss(3),fraction(3),shift(2),weight(2),cis(2)
    integer :: order(4)
    fz=0; bulk=0
    if (sum(k(1557:1560))==0) return  ! M0
    weight=[sum(k(1557:1558)),sum(k(1559:1560))]
    cis=k([1557,1559])/weight
    weight=weight/sum(k(1557:1563))
    shift=k(1580:1581)+k(1904:1905)+k(1945:1946)
    no=bath(ind_NO); ho2=bath(ind_HO2); no3=bath(ind_NO3); ro2=bath(ind_RO2POOL)
    loss(1)=sum(k(286:287))*no+k(288)*no3+k(289)*ho2+sum(k(290:292))*ro2
    loss(2)=sum(k(342:343))*no+k(345)*no3+k(346)*ho2+sum(k(347:348))*ro2+k(1582)
    loss(3)=sum(k(1584:1585))*no+k(1930)*ho2+k(1931)*no3+sum(k(1932:1934))*ro2+shift(1)
    call stationary_fractions(k(forward(1:4)),k(reverse(1:4)),loss,cis(1),fraction)
    fz(1)=fraction(3)
    loss(1)=sum(k(392:393))*no+k(394)*no3+k(395)*ho2+sum(k(396:398))*ro2
    loss(2)=sum(k(429:430))*no+k(432)*no3+k(433)*ho2+sum(k(434:436))*ro2+k(1583)
    loss(3)=sum(k(1586:1587))*no+k(1935)*ho2+k(1936)*no3+sum(k(1937:1939))*ro2+shift(2)
    order=[8,7,6,5]
    call stationary_fractions(k(forward(order)),k(reverse(order)),loss,cis(2),fraction)
    fz(2)=fraction(3)
    bulk=sum(weight*fz*shift)
  end subroutine
end module peroxy_balance
