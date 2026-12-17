module diagnostics
  use mechanism_indices
  use chemistry, only: mechanism_t, z_ids, allyl_ids, rate16, native_ratio, dhp_shift
  use mcm_Global, only: c,rconst,temp
  use constants_mcm, only: m, h2o, j, j_no2, j_hono, j_o3_o1d, j_macr_h, j_macr_hco
  use mcm_Monitor, only: spc_names
  use peroxy_balance, only: steady_bulk
  implicit none
  private
  integer, parameter :: c1_pool(*)=[ind_ISOPAO2,ind_ISOPBO2,ind_CISOPAO2]
  integer, parameter :: c4_pool(*)=[ind_ISOPCO2,ind_ISOPDO2,ind_CISOPCO2]
  integer, parameter :: secondary(*)=[ind_HMVKAO2,ind_HMVKBO2,ind_MACO3,ind_MACRO2,ind_MACROHO2]
  ! First seven are the Novelli measurement operators. Additional species
  ! requested in the experiment file are reported as raw number densities.
  character(32), parameter, public :: names(*)=[character(32) :: &
       'OH_cm3','HO2star_cm3','RO2star_cm3','kOH_s','ISOP_ppb','PRODUCT_ppb','CO_delta_ppb', &
       'HO2_cm3','RO2_cm3','NO_ppb','NO2_ppb','O3_ppb','HONO_cm3','HCHO_ppb','MVK_ppb','MACR_ppb', &
       'HPALD1_ppb','HPALD4_ppb','HPCE1_ppt','HPCE4_ppt','diHPCARP1_cm3','diHPCARP4_cm3', &
       'DHPMEK_ppb','DHPMPAL_ppb','ISOPOOH_ppb','ISOPAOOH_ppb','ISOPBOOH_ppb','ISOPCOOH_ppb', &
       'ISOPDOOH_ppb','ISOP34OOH_ppb','IEPOX_ppb','MGLYOX_ppb','GLYOX_ppb','ACETOL_ppb', &
       'Z1_cm3','Z4_cm3','ZZOH1_cm3','ZZOH4_cm3','RO2_C1_cm3','RO2_C4_cm3', &
       'k16_C1_s','k16_C4_s','Keq_C1','Keq_C4','kbulk_C1_s','kbulk_C4_s','kbulk_s', &
       'F16_C1','F16_C4','F_HPALD_C1','F_HPALD_C4','F_DHP_C1','F_DHP_C4','F_HPCE_C1','F_HPCE_C4', &
       'F_unassigned_C1','F_unassigned_C4','kDHP_C1_s','kDHP_C4_s','JHPALD_C1_s','JHPALD_C4_s', &
       'OH_primary','OH_regeneration','T_K','air_cm3','water_cm3','JNO2_s','JHONO_s','JMACR_s', &
       'fZ_ss_C1','fZ_ss_C4','kbulk_ss_s','fZ_ss_298_C1','fZ_ss_298_C4','kbulk_ss_298_s', &
       'cum_F16_C1_ppb','cum_F16_C4_ppb','cum_F_HPALD_C1_ppb','cum_F_HPALD_C4_ppb', &
       'cum_F_DHP_C1_ppb','cum_F_DHP_C4_ppb','cum_F_HPCE_C1_ppb','cum_F_HPCE_C4_ppb', &
       'cum_F_unassigned_C1_ppb','cum_F_unassigned_C4_ppb']
  integer, parameter, public :: nmetrics=size(names)
  ! Seven measured signals followed by the four case-resolved products.
  integer, parameter, public :: trace_ids(*)=[1,2,3,4,5,6,7,17,18,19,20]
  public :: observe, write_header
contains
  subroutine write_header(u,ids)
    integer, intent(in) :: u,ids(:)
    integer :: i
    write(u,'(a)',advance='no') 'time_s,observed'
    do i=1,nmetrics
      write(u,'(a)',advance='no') ','//trim(names(i))
    end do
    do i=1,size(ids)
      write(u,'(a)',advance='no') ',raw_'//trim(spc_names(ids(i)))
    end do
    write(u,'(a)') ''
  end subroutine

  subroutine observe(mech,rates298,values)
    type(mechanism_t), intent(in) :: mech
    real(dp), intent(in) :: rates298(nreact)
    real(dp), intent(out) :: values(nmetrics)
    real(dp) :: ppb, pool(2), isopooh, interference, koh, y, primary, re, k16(2), eq(2)
    real(dp) :: f16(2), hpal(2), dhp(2), epox(2), unknown(2), allyl(2)
    real(dp) :: fz(2),fz298(2),bulk,bulk298
    ppb=1.e9_dp/m
    pool=[sum(c(c1_pool)),sum(c(c4_pool))]
    isopooh=sum(c(isopooh_ids))
    interference=0.30_dp*(sum(pool)+c(ind_ISOP34O2))+0.10_dp*sum(c(secondary))
    ! Gross OH reactivity. ISOPOOH reactions alone are excluded at generation.
    koh=rconst(1953)+dot_product(rconst(oh_rx),c(oh_partner))
    k16=rate16()
    f16=k16*c(z_ids)
    call steady_bulk(rconst,c,fz,bulk)
    call steady_bulk(rates298,c,fz298,bulk298)
    allyl=c(allyl_ids)
    hpal=rconst(1580:1581)*c(z_ids)+rconst(1947:1948)*allyl
    dhp=rconst(1904:1905)*c(z_ids)+rconst(1949:1950)*allyl
    epox=rconst(1951:1952)*allyl
    unknown=rconst(1958:1959)*allyl
    eq=0
    if (mech%pathway/='m0') eq=[native_ratio(1),native_ratio(2)]
    ! Novelli equation 2. A zero denominator has no physical RE.
    y=2*rconst(13)/(rconst(6)+rconst(13))
    primary=c(ind_O3)*j(j_o3_o1d)*y+c(ind_HONO)*j(j_hono)
    re=0
    if (koh*c(ind_OH)>0) re=1-primary/(koh*c(ind_OH))
    values=[c(ind_OH),c(ind_HO2)+interference,c(ind_OH)+c(ind_RO2POOL)-interference,koh, &
         c(ind_C5H8)*ppb,(c(ind_MVK)+c(ind_MACR)+isopooh)*ppb,c(ind_CO)*ppb, &
         c(ind_HO2),c(ind_RO2POOL),c([ind_NO,ind_NO2,ind_O3])*ppb,c(ind_HONO), &
         c([ind_HCHO,ind_MVK,ind_MACR,ind_C5HPALD1,ind_C5HPALD2])*ppb, &
         c([ind_HPCE1,ind_HPCE4])*ppb*1000,c([ind_C536O2,ind_C537O2]),c([ind_DHPMEK,ind_DHPMPAL])*ppb, &
         isopooh*ppb,c([ind_ISOPAOOH,ind_ISOPBOOH,ind_ISOPCOOH,ind_ISOPDOOH,ind_ISOP34OOH])*ppb, &
         sum(c([ind_IEPOXA,ind_IEPOXB,ind_IEPOXC]))*ppb,c([ind_MGLYOX,ind_GLYOX,ind_ACETOL])*ppb, &
         c(z_ids),allyl,pool,k16,eq,f16/max(pool,tiny(1._dp)),sum(f16)/max(sum(pool),tiny(1._dp)), &
         f16,hpal,dhp,epox,unknown,rconst(dhp_shift),sum(rconst(1614:1615)),sum(rconst(1638:1639)), &
         primary,re,temp,m,h2o,j(j_no2),j(j_hono),j(j_macr_h)+j(j_macr_hco),fz,bulk,fz298,bulk298,c(counter_ids)*ppb]
  end subroutine
end module diagnostics
