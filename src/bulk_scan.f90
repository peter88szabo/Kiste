program bulk_scan
  ! Fixed traditional sink diagnostic for Peeters et al. (2014), SI S4.
  ! The chamber calculation uses separate, time-dependent losses instead.
  use iso_fortran_env, only: output_unit
  use mcm_Parameters, only: dp
  use mcm_Global, only: c,rconst
  use chemistry, only: mechanism_t,read_mechanism,forward,reverse,rate16
  use experiment_data, only: experiment_t,forcing_t,set_environment
  use peroxy_balance, only: stationary_fractions
  implicit none
  type(experiment_t) :: box
  type(forcing_t) :: env
  type(mechanism_t) :: model
  integer, parameter :: grid(*)=[290,295,298,300,305,310,315,320]
  integer, parameter :: idx(4,2)=reshape([1,2,3,4,8,7,6,5],[4,2])
  integer :: file,it,step,i,order(4),p,q
  character(2048) :: path
  real(dp) :: t,ktr,k16(2),sink(3),f(3),fz(2),cis(2),weight(2),bulk(2)
  if (command_argument_count()<1) error stop 'Usage: bulk_scan MODEL.nml ...'
  c=0
  box%background=0; box%hono=0; box%hold=.true.
  env%field=0; env%field(2)=1013.25_dp; env%illuminated=.false.
  write(output_unit,'(a)') 'model,T_K,ktr_s,fZ_C1,fZ_C4,k16_C1_s,k16_C4_s,bulk_C1_s,bulk_C4_s,'// &
       'bulk_york_weights_s,bulk_peeters_weights_s'
  do file=1,command_argument_count()
    call get_command_argument(file,path)
    call read_mechanism(trim(path),model)
    if (model%pathway=='m0') error stop 'M0 has no reversible primary exchange'
    p=index(path,'/',back=.true.)+1
    q=index(path,'.nml',back=.true.)-1
    if (q<p) q=len_trim(path)
    do it=1,size(grid)
      t=grid(it); env%field(1)=t
      call set_environment(box,model,env,.true.)
      k16=rate16()
      weight=[sum(rconst(1557:1558)),sum(rconst(1559:1560))]
      cis=rconst([1557,1559])/weight
      weight=weight/sum(rconst(1557:1563))
      do step=10,100
        ktr=step*.001_dp
        do i=1,2
          order=idx(:,i)
          sink=[ktr,ktr+rconst(1581+i),ktr+k16(i)]
          call stationary_fractions(rconst(forward(order)),rconst(reverse(order)),sink,cis(i),f)
          fz(i)=f(3)
        end do
        bulk=fz*k16
        write(output_unit,'(a,",",i0,9(",",es22.13e3))') path(p:q),grid(it),ktr,fz,k16,bulk, &
             dot_product(weight,bulk),dot_product([.62_dp,.31_dp],bulk)
      end do
    end do
  end do
end program bulk_scan
