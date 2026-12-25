! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
!
!        CCCCCCCCCCCCC                    NNNNNNNN        NNNNNNNN    SSSSSSSSSSSSSSS
!     CCC::::::::::::C                    N:::::::N       N::::::N  SS:::::::::::::::S
!   CC:::::::::::::::C                    N::::::::N      N::::::N S:::::SSSSSS::::::S
!  C:::::CCCCCCCC::::C                    N:::::::::N     N::::::N S:::::S     SSSSSSS
! C:::::C       CCCCCC   aaaaaaaaaaaaa    N::::::::::N    N::::::N S:::::S
!C:::::C                 a::::::::::::a   N:::::::::::N   N::::::N S:::::S
!C:::::C                 aaaaaaaaa:::::a  N:::::::N::::N  N::::::N  S::::SSSS
!C:::::C                          a::::a  N::::::N N::::N N::::::N   SS::::::SSSSS
!C:::::C                   aaaaaaa:::::a  N::::::N  N::::N:::::::N     SSS::::::::SS
!C:::::C                 aa::::::::::::a  N::::::N   N:::::::::::N        SSSSSS::::S
!C:::::C                a::::aaaa::::::a  N::::::N    N::::::::::N             S:::::S
! C:::::C       CCCCCC a::::a    a:::::a  N::::::N     N:::::::::N             S:::::S
!  C:::::CCCCCCCC::::C a::::a    a:::::a  N::::::N      N::::::::N SSSSSSS     S:::::S
!   CC:::::::::::::::C a:::::aaaa::::::a  N::::::N       N:::::::N S::::::SSSSSS:::::S
!     CCC::::::::::::C  a::::::::::aa:::a N::::::N        N::::::N S:::::::::::::::SS
!        CCCCCCCCCCCCC   aaaaaaaaaa  aaaa NNNNNNNN         NNNNNNN  SSSSSSSSSSSSSSS
!-------------------------------------------------------------------------------------
! CaNS -- Canonical Navier-Stokes Solver
!-------------------------------------------------------------------------------------
program cans
  use, intrinsic :: iso_fortran_env, only: compiler_version,compiler_options
  use, intrinsic :: iso_c_binding  , only: C_PTR
  use, intrinsic :: ieee_arithmetic, only: is_nan => ieee_is_nan
  use mpi
  use decomp_2d
  use mod_bound          , only: HALO_NONE,HALO_UPPER,HALO_BOTH,boundp,bounduvw,updt_rhs_b
  use mod_chkdiv         , only: chkdiv
  use mod_chkdt          , only: chkdt
  use mod_common_mpi     , only: myid,ierr,dinfo_dtdma
  use mod_correc         , only: correc
  use mod_fft            , only: fftini,fftend
  use mod_fillps         , only: fillps
  use mod_initflow       , only: initflow,initscal
  use mod_initgrid       , only: initgrid,save_grid
  use mod_initmpi        , only: initmpi
  use mod_initsolver     , only: initsolver
  use mod_load           , only: load_one
  use mod_mom            , only: cmpt_wallshear
  use mod_rk             , only: rk,rk_scal,bulk_forcing_wall_shear
  use mod_output         , only: is_output_due, &
                                 out0d,gen_alias,out1d,out1d_chan,out2d,out3d,write_log_output,write_visu_2d,write_visu_3d
  use mod_param          , only: ng,l,dl,dli, &
                                 gtype,gr, &
                                 cfl,dtmax,dt_f, &
                                 visc,alpha_max, &
                                 inivel,is_wallturb, &
                                 nstep,time_max,tw_max,stop_type, &
                                 restart,is_overwrite_save,nsaves_max, &
                                 icheck,iout0d,iout1d,iout2d,iout3d,isave, &
                                 tout0d,tout1d,tout2d,tout3d,tsave, &
                                 cbcvel,bcvel,cbcpre,bcpre, &
                                 is_forced,bforce,velf, &
                                 is_bulk_forcing_wall_shear, &
                                 gacc,nscal,beta, &
                                 dims, &
                                 nb,is_bound, &
                                 rkcoeff,small, &
                                 datadir,io_ext, &
                                 read_input, &
                                 is_debug,is_debug_poisson, &
                                 is_timing, &
                                 is_impdiff,is_impdiff_1d, &
                                 is_poisson_dtdma, &
                                 is_mask_divergence_check, &
                                 nh_v,nh_p,nh_s,nh_g
  use mod_sanity         , only: test_sanity_input,test_sanity_solver
  use mod_scal           , only: scalar,initialize_scalars,bulk_forcing_s
  use mod_solve_helmholtz, only: solve_helmholtz,rhs_bound
#if !(defined(_OPENACC) || defined(_OPENMP))
  use mod_solver         , only: solver
#else
  use mod_solver_gpu     , only: solver => solver_gpu
  use mod_workspaces     , only: init_wspace_arrays,set_cufft_wspace,cudecomp_finalize
  use mod_common_cudecomp, only: istream_acc_queue_1,ap_z_dtdma
#endif
  use mod_updatep        , only: updatep
  use mod_posix          , only: rename_file,read_link
  use mod_utils          , only: bulk_mean
#if defined(_OPENACC) || defined(_OPENMP)
  use mod_utils          , only: device_memory_footprint
#endif
  use mod_types
  use omp_lib
  implicit none
  integer , dimension(3) :: lo,hi,n,n_x_fft,n_y_fft,lo_z,hi_z,n_z
  real(rp), target, allocatable, dimension(:,:,:) :: u,v,w,p,pp
  real(rp), allocatable, dimension(:,:,:) :: dudtrko,dvdtrko,dwdtrko
  real(rp), dimension(0:1,3,3) :: tau,tauo
  real(rp), dimension(3) :: f
#if !(defined(_OPENACC) || defined(_OPENMP)) || defined(_USE_HIP)
  type(C_PTR), dimension(2,2) :: arrplanp
#else
  integer    , dimension(2,2) :: arrplanp
#endif
  real(rp), allocatable, dimension(:,:) :: lambdaxyp
  real(rp), allocatable, dimension(:) :: ap,bp,cp
  integer , dimension(3) :: n_z_d
  real(rp), allocatable, dimension(:,:,:) :: ap_d,cp_d
  logical :: is_dtdma_update_p
  real(rp) :: normfftp
  type(rhs_bound) :: rhsbp
  real(rp) :: alpha
#if !(defined(_OPENACC) || defined(_OPENMP)) || defined(_USE_HIP)
  type(C_PTR), dimension(2,2) :: arrplanu,arrplanv,arrplanw
#else
  integer    , dimension(2,2) :: arrplanu,arrplanv,arrplanw
#endif
  real(rp), allocatable, dimension(:,:) :: lambdaxyu,lambdaxyv,lambdaxyw
  real(rp), allocatable, dimension(:) :: au,av,aw,bu,bv,bw,cu,cv,cw
  real(rp) :: normfftu,normfftv,normfftw
  type(rhs_bound) :: rhsbu,rhsbv,rhsbw
  !
  real(rp) :: dt,dti,dt_cfl,time,time_start,dtrk,dtrki,divtot,divmax
  integer :: irk,istep,iunit
  real(rp), allocatable, dimension(:) :: dzc  ,dzf  ,zc  ,zf  ,dzci  ,dzfi, &
                                         dzc_g,dzf_g,zc_g,zf_g,dzci_g,dzfi_g, &
                                         xc_g,xf_g,yc_g,yf_g, &
                                         grid_vol_ratio_c,grid_vol_ratio_f
  real(rp) :: meanvelu,meanvelv,meanvelw
  real(rp), dimension(3) :: dpdl
  logical , dimension(3) :: is_forced_rk
  integer , dimension(2) :: halos_correc
  !
  type(scalar), target, allocatable, dimension(:) :: scalars
  type(scalar), pointer :: s
  real(rp) :: meanscal
  real(rp), allocatable, dimension(:) :: fs
  integer :: iscal,is
  !
  !real(rp), allocatable, dimension(:) :: var
  real(rp), dimension(42) :: var
  !
  real(rp) :: dt12,dt12av,dt12min,dt12max
  real(dp) :: twi,tw
  !
  integer  :: savecounter
  character(len=7  ) :: fldnum
  character(len=3  ) :: scalnum
  character(len=4  ) :: chkptnum
  character(len=100) :: filename
  character(len=256) :: fname_save
  logical :: is_save_tmp,is_saved,is_written
  integer :: istat
  type :: arr_ptr
    real(rp), pointer, contiguous , dimension(:,:,:) :: arr
  end type arr_ptr
  type(arr_ptr)    , allocatable, dimension(:) ::   io_vars
  integer          , allocatable, dimension(:,:) ::    nh_io
  character(len=10), allocatable, dimension(:) :: c_io_vars
  integer :: k,kk
  logical :: is_done,kill
  !
  call MPI_INIT(ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
  !
  ! read parameter file
  !
  call read_input(myid)
  !
  ! initialize MPI/OpenMP
  !
  call initmpi(ng,dims,cbcpre,nh_g,lo,hi,n,n_x_fft,n_y_fft,lo_z,hi_z,n_z,nb,is_bound)
  twi = MPI_WTIME()
  savecounter = 0
  !
  ! allocate variables
  !
  allocate(u( 1-nh_v:n(1)+nh_v,1-nh_v:n(2)+nh_v,1-nh_v:n(3)+nh_v), &
           v( 1-nh_v:n(1)+nh_v,1-nh_v:n(2)+nh_v,1-nh_v:n(3)+nh_v), &
           w( 1-nh_v:n(1)+nh_v,1-nh_v:n(2)+nh_v,1-nh_v:n(3)+nh_v), &
           p( 1-nh_p:n(1)+nh_p,1-nh_p:n(2)+nh_p,1-nh_p:n(3)+nh_p), &
           pp(1-nh_p:n(1)+nh_p,1-nh_p:n(2)+nh_p,1-nh_p:n(3)+nh_p))
  allocate(dudtrko(n(1),n(2),n(3)), &
           dvdtrko(n(1),n(2),n(3)), &
           dwdtrko(n(1),n(2),n(3)))
  allocate(lambdaxyp(n_z(1),n_z(2)))
  allocate(ap(n_z(3)),bp(n_z(3)),cp(n_z(3)))
  if(is_poisson_dtdma) then
#if defined(_OPENACC) || defined(_OPENMP)
    n_z_d(:) = ap_z_dtdma%shape(:)
#else
    n_z_d(:) = dinfo_dtdma%zsz(:)
#endif
    allocate(ap_d(n_z_d(1),n_z_d(2),n_z_d(3)), &
             cp_d(n_z_d(1),n_z_d(2),n_z_d(3)))
  end if
  allocate(dzc( 1-nh_g:n(3)+nh_g), &
           dzf( 1-nh_g:n(3)+nh_g), &
           zc(  1-nh_g:n(3)+nh_g), &
           zf(  1-nh_g:n(3)+nh_g), &
           dzci(1-nh_g:n(3)+nh_g), &
           dzfi(1-nh_g:n(3)+nh_g))
  allocate(dzc_g( 1-nh_g:ng(3)+nh_g), &
           dzf_g( 1-nh_g:ng(3)+nh_g), &
           zc_g(  1-nh_g:ng(3)+nh_g), &
           zf_g(  1-nh_g:ng(3)+nh_g), &
           dzci_g(1-nh_g:ng(3)+nh_g), &
           dzfi_g(1-nh_g:ng(3)+nh_g))
  allocate(xc_g(1-nh_g:ng(1)+nh_g),xf_g(1-nh_g:ng(1)+nh_g), &
           yc_g(1-nh_g:ng(2)+nh_g),yf_g(1-nh_g:ng(2)+nh_g))
  allocate(grid_vol_ratio_c,mold=dzc)
  allocate(grid_vol_ratio_f,mold=dzf)
  allocate(rhsbp%x(n(2),n(3),0:1), &
           rhsbp%y(n(1),n(3),0:1), &
           rhsbp%z(n(1),n(2),0:1))
  if(is_impdiff) then
    allocate(lambdaxyu(n_z(1),n_z(2)), &
             lambdaxyv(n_z(1),n_z(2)), &
             lambdaxyw(n_z(1),n_z(2)))
    allocate(au(n_z(3)),bu(n_z(3)),cu(n_z(3)), &
             av(n_z(3)),bv(n_z(3)),cv(n_z(3)), &
             aw(n_z(3)),bw(n_z(3)),cw(n_z(3)))
    allocate(rhsbu%x(n(2),n(3),0:1), &
             rhsbu%y(n(1),n(3),0:1), &
             rhsbu%z(n(1),n(2),0:1), &
             rhsbv%x(n(2),n(3),0:1), &
             rhsbv%y(n(1),n(3),0:1), &
             rhsbv%z(n(1),n(2),0:1), &
             rhsbw%x(n(2),n(3),0:1), &
             rhsbw%y(n(1),n(3),0:1), &
             rhsbw%z(n(1),n(2),0:1))
  end if
  !
  allocate(scalars(nscal))
  call initialize_scalars(scalars,nscal,n,nh_s,n_z)
  allocate(fs(nscal))
  !$acc enter data copyin(scalars(:))
  !
  if(is_debug) then
    if(myid == 0) print*, '*** CaNS build information ***'
    if(myid == 0) print*, 'Compiler version: ', compiler_version()
    if(myid == 0) print*, 'Compiler options: ', compiler_options()
    block
      character(len=MPI_MAX_LIBRARY_VERSION_STRING) :: mpi_version
      integer :: ilen
      call MPI_GET_LIBRARY_VERSION(mpi_version,ilen,ierr)
      if(myid == 0) print*, 'MPI version: ', trim(mpi_version)
    end block
    if(myid == 0) print*, ''
  end if
  if(myid == 0) print*, '*******************************'
  if(myid == 0) print*, '*** Beginning of simulation ***'
  if(myid == 0) print*, '*******************************'
  if(myid == 0) print*, ''
  call initgrid(gtype,ng(3),nh_g,gr,l(3),dzc_g,dzf_g,zc_g,zf_g,cbcpre(0,3)//cbcpre(1,3) == 'PP')
  do kk=1-nh_g,ng(1)+nh_g
    xc_g(kk) = (kk-0.5_rp)*dl(1)
    xf_g(kk) = kk*dl(1)
  end do
  do kk=1-nh_g,ng(2)+nh_g
    yc_g(kk) = (kk-0.5_rp)*dl(2)
    yf_g(kk) = kk*dl(2)
  end do
  if(myid == 0) then
    open(newunit=iunit,file=trim(datadir)//'geometry.out',status='replace')
    write(iunit,'(*(1x,i0))') ng(1),ng(2),ng(3)
    write(iunit,'(*(1x,es24.16e3))') l(1),l(2),l(3)
    close(iunit)
    call save_grid(datadir,'grid',ng,nh_g,zc_g,zf_g,dzc_g,dzf_g)
  end if
  !$acc        enter data copyin(lo,hi,n) async
  !$omp target enter data map(to:lo,hi,n)
  !$acc        enter data copyin(bforce,dl,dli,l) async
  !$omp target enter data map(to:bforce,dl,dli,l)
  !$acc        enter data copyin(gacc) async
  !$omp target enter data map(to:gacc)
  !$acc        enter data copyin(zc_g,zf_g,dzc_g,dzf_g) async
  !$omp target enter data map(to:zc_g,zf_g,dzc_g,dzf_g)
  !$acc        enter data create(   zc,zf,dzc,dzf,dzci,dzfi,dzci_g,dzfi_g) async
  !$omp target enter data map(alloc:zc,zf,dzc,dzf,dzci,dzfi,dzci_g,dzfi_g)
  !
  !$acc parallel     loop default(present) private(k) async
  !$omp target teams loop                  private(k)
  do kk=lo(3)-nh_g,hi(3)+nh_g
    k = kk-(lo(3)-1)
    zc( k) = zc_g(kk)
    zf( k) = zf_g(kk)
    dzc(k) = dzc_g(kk)
    dzf(k) = dzf_g(kk)
    dzci(k) = dzc(k)**(-1)
    dzfi(k) = dzf(k)**(-1)
  end do
  !$acc        data copy(  ng) async
  !$omp target data map(to:ng)
  !$acc parallel     loop default(present) async
  !$omp target teams loop
  do k=1-nh_g,ng(3)+nh_g
    dzci_g(k) = dzc_g(k)**(-1)
    dzfi_g(k) = dzf_g(k)**(-1)
  end do
  !$omp end target data
  !$acc end        data
  !$acc        enter data create(   grid_vol_ratio_c,grid_vol_ratio_f) async
  !$omp target enter data map(alloc:grid_vol_ratio_c,grid_vol_ratio_f)
  !$acc parallel     loop default(present) async
  !$omp target teams loop
  do k=1-nh_g,n(3)+nh_g
    grid_vol_ratio_c(k) = dl(1)*dl(2)*dzc(k)/(l(1)*l(2)*l(3))
    grid_vol_ratio_f(k) = dl(1)*dl(2)*dzf(k)/(l(1)*l(2)*l(3))
  end do
  !$acc update self(       zc,zf,dzc,dzf,dzci,dzfi) async
  !$omp target update from(zc,zf,dzc,dzf,dzci,dzfi)
  !$acc        exit data copyout( zc_g,zf_g,dzc_g,dzf_g,dzci_g,dzfi_g) async ! not needed on the device
  !$omp target exit data map(from:zc_g,zf_g,dzc_g,dzf_g,dzci_g,dzfi_g)
  !$acc wait
  !
  ! test input files before proceeding with the calculation
  !
  call test_sanity_input(ng,dims,stop_type,cbcvel,cbcpre,bcvel,bcpre,is_forced)
  !
  ! initialize Poisson solver
  !
  call initsolver(ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dli,dzci_g,dzfi_g,cbcpre,bcpre(:,:), &
                  lambdaxyp,['c','c','c'],ap,bp,cp,arrplanp,normfftp,rhsbp%x,rhsbp%y,rhsbp%z)
  !$acc        enter data copyin(lambdaxyp,ap,bp,cp) async
  !$omp target enter data map(to:lambdaxyp,ap,bp,cp)
  !$acc        enter data copyin(rhsbp,rhsbp%x,rhsbp%y,rhsbp%z) async
  !$omp target enter data map(to:rhsbp,rhsbp%x,rhsbp%y,rhsbp%z)
  if(is_poisson_dtdma) then
    !$acc        enter data create(   ap_d,cp_d) async
    !$omp target enter data map(alloc:ap_d,cp_d)
  end if
  !$acc wait
  if(is_impdiff) then
    call initsolver(ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dli,dzci_g,dzfi_g,cbcvel(:,:,1),bcvel(:,:,1), &
                    lambdaxyu,['f','c','c'],au,bu,cu,arrplanu,normfftu,rhsbu%x,rhsbu%y,rhsbu%z)
    call initsolver(ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dli,dzci_g,dzfi_g,cbcvel(:,:,2),bcvel(:,:,2), &
                    lambdaxyv,['c','f','c'],av,bv,cv,arrplanv,normfftv,rhsbv%x,rhsbv%y,rhsbv%z)
    call initsolver(ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dli,dzci_g,dzfi_g,cbcvel(:,:,3),bcvel(:,:,3), &
                    lambdaxyw,['c','c','f'],aw,bw,cw,arrplanw,normfftw,rhsbw%x,rhsbw%y,rhsbw%z)
    do iscal=1,nscal
      s => scalars(iscal)
      call initsolver(ng,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,dli,dzci_g,dzfi_g,s%cbc,s%bc, &
                      s%lambdaxy,['c','c','c'],s%a,s%b,s%c,s%arrplan,s%normfft, &
                      s%rhsb%x,s%rhsb%y,s%rhsb%z)
    end do
    if(is_impdiff_1d) then
      deallocate(lambdaxyu,lambdaxyv,lambdaxyw)
      call fftend(arrplanu)
      call fftend(arrplanv)
      call fftend(arrplanw)
      deallocate(rhsbu%x,rhsbu%y,rhsbv%x,rhsbv%y,rhsbw%x,rhsbw%y)
      do iscal=1,nscal
        s => scalars(iscal)
        deallocate(s%rhsb%x,s%rhsb%y)
        deallocate(s%lambdaxy)
        call fftend(s%arrplan)
      end do
    end if
    !$acc        enter data copyin(lambdaxyu,au,bu,cu,lambdaxyv,av,bv,cv,lambdaxyw,aw,bw,cw) async
    !$omp target enter data map(to:lambdaxyu,au,bu,cu,lambdaxyv,av,bv,cv,lambdaxyw,aw,bw,cw)
    !$acc        enter data copyin(rhsbu,rhsbu%x,rhsbu%y,rhsbu%z) async
    !$omp target enter data map(to:rhsbu,rhsbu%x,rhsbu%y,rhsbu%z)
    !$acc        enter data copyin(rhsbv,rhsbv%x,rhsbv%y,rhsbv%z) async
    !$omp target enter data map(to:rhsbv,rhsbv%x,rhsbv%y,rhsbv%z)
    !$acc        enter data copyin(rhsbw,rhsbw%x,rhsbw%y,rhsbw%z) async
    !$omp target enter data map(to:rhsbw,rhsbw%x,rhsbw%y,rhsbw%z)
    do iscal=1,nscal
      s => scalars(iscal)
      !$acc        enter data copyin(s%lambdaxy,s%a,s%b,s%c) async
      !$omp target enter data map(to:s%lambdaxy,s%a,s%b,s%c)
      !$acc        enter data copyin(s%rhsb,s%rhsb%x,s%rhsb%y,s%rhsb%z) async
      !$omp target enter data map(to:s%rhsb,s%rhsb%x,s%rhsb%y,s%rhsb%z)
    end do
    !$acc wait
  end if
#if defined(_OPENACC) || defined(_OPENMP)
  !
  ! determine workspace sizes and allocate the memory
  !
  call init_wspace_arrays()
  call set_cufft_wspace(pack(arrplanp,.true.),istream_acc_queue_1)
  if(is_impdiff .and. .not.is_impdiff_1d) then
    call set_cufft_wspace(pack(arrplanu,.true.),istream_acc_queue_1)
    call set_cufft_wspace(pack(arrplanv,.true.),istream_acc_queue_1)
    call set_cufft_wspace(pack(arrplanw,.true.),istream_acc_queue_1)
    do iscal=1,nscal
      call set_cufft_wspace(pack(scalars(iscal)%arrplan,.true.),istream_acc_queue_1)
    end do
  end if
  if(myid == 0) print*,'*** Device memory footprint (Gb): ', &
                  device_memory_footprint(n,nh_v,nh_p,nh_s,nh_g,n_z,nscal)/(1._sp*1024**3), ' ***'
#endif
  if(is_debug_poisson) then
    call test_sanity_solver(ng,lo,hi,n,nh_v,nh_p,nh_g,n_x_fft,n_y_fft,lo_z,hi_z,n_z,l,dl,dli, &
                            dzc,dzf,dzci,dzfi,dzci_g,dzfi_g,nb,is_bound,cbcvel,cbcpre,bcvel,bcpre)
  end if
  !
  allocate(io_vars(4+nscal),c_io_vars(4+nscal),nh_io(3,4+nscal)) ! u,v,w,p,scalars
  nh_io(:,1:3) = nh_v; nh_io(:,4) = nh_p; nh_io(:,5:) = nh_s
  io_vars(1)%arr => u; c_io_vars(1) = 'u'
  io_vars(2)%arr => v; c_io_vars(2) = 'v'
  io_vars(3)%arr => w; c_io_vars(3) = 'w'
  io_vars(4)%arr => p; c_io_vars(4) = 'p'
  do iscal=1,nscal
    write(scalnum,'(i3.3)') iscal
    io_vars(4+iscal)%arr => scalars(iscal)%val; c_io_vars(4+iscal) = 's_'//scalnum
  end do
  !
  is_dtdma_update_p = .true.
  !
  u(:,:,:)  = 0.
  v(:,:,:)  = 0.
  w(:,:,:)  = 0.
  p(:,:,:)  = 0.
  pp(:,:,:) = 0.
  do iscal=1,nscal
    scalars(iscal)%val(:,:,:) = 0.
  end do
  if(.not.restart) then
    istep = 0
    time = 0.
    call initflow(inivel,cbcvel,bcvel,ng,lo,nh_v,nh_p,nh_g,l,dl,zc,zf,dzc,dzf,visc, &
                  is_forced,velf,bforce,is_wallturb,u,v,w,p)
    do iscal=1,nscal
      s => scalars(iscal)
      call initscal(s%ini,s%bc,ng,lo,nh_s,nh_g,l,dl,zc,dzf,s%alpha,s%is_forced,s%scalf,s%val)
    end do
    if(myid == 0) print*, '*** Initial condition successfully set ***'
  else
    do is=1,4+nscal
      call load_one('r',trim(datadir)//'fld_'//trim(c_io_vars(is))//trim(io_ext), &
                    MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                    is_check_time=is > 1)
    end do
    if(myid == 0) print*, '*** Checkpoint loaded at time = ', time, 'time step = ', istep, '. ***'
    if(is_overwrite_save.and.nsaves_max > 0) then
      if(myid == 0) then
        istat = read_link(trim(datadir)//'fld_'//trim(c_io_vars(1))//trim(io_ext),fname_save)
        if(istat == 0) read(fname_save(5:8),'(i4)',iostat=istat) savecounter
        if(istat /= 0) savecounter = 0
      end if
      call MPI_BCAST(savecounter,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    end if
  end if
  !$acc        enter data copyin(u,v,w,p,pp,dudtrko,dvdtrko,dwdtrko)
  !$omp target enter data map(to:u,v,w,p,pp,dudtrko,dvdtrko,dwdtrko)
  call bounduvw(cbcvel,n,nh_v,nh_g,bcvel,nb,is_bound,dl,dzc,dzf,u,v,w,restart)
  call boundp(cbcpre,n,nh_p,nh_g,bcpre,nb,is_bound,dl,dzc,p,1)
  do iscal=1,nscal
    s => scalars(iscal)
    !$acc        enter data copyin(s%val,s%dsdtrko) async(1)
    !$omp target enter data map(to:s%val,s%dsdtrko)
    call boundp(s%cbc,n,nh_s,nh_g,s%bc,nb,is_bound,dl,dzc,s%val)
  end do
  !$acc wait
  !
  ! post-process and write initial condition
  !
  write(fldnum,'(i7.7)') istep
  !$acc wait ! not needed but to prevent possible future issues
  !$acc        update self(u,v,w,p)
  !$omp target update from(u,v,w,p)
  do iscal=1,nscal
    !$acc        update self(scalars(iscal)%val)
    !$omp target update from(scalars(iscal)%val)
  end do
  if(is_output_due(istep,iout1d,tout1d,time,time,restart)) then
    include 'out1d.h90'
  end if
  if(is_output_due(istep,iout2d,tout2d,time,time,restart)) then
    include 'out2d.h90'
  end if
  if(is_output_due(istep,iout3d,tout3d,time,time,restart)) then
    include 'out3d.h90'
  end if
  !
  call chkdt(n,nh_v,nh_g,dl,dzci,dzfi,visc,alpha_max,u,v,w,dt_cfl)
  dt = merge(dt_f,min(cfl*dt_cfl,dtmax),dt_f > 0.)
  if(myid == 0) print*, 'dt_cfl = ', dt_cfl, 'dt = ', dt
  dti = 1./dt
  kill = .false.
  is_forced_rk(:) = is_forced(:).and..not.is_bulk_forcing_wall_shear
  halos_correc(:) = merge(HALO_BOTH,[HALO_UPPER,HALO_NONE],nh_v > nh_p)
  tau(:,:,:) = 0.
  !
  ! main loop
  !
  if(myid == 0) print*, '*** Calculation loop starts now ***'
  is_done = .false.
  do while(.not.is_done)
    if(is_timing) then
      !$acc wait(1)
      dt12 = MPI_WTIME()
    end if
    istep = istep + 1
    time_start = time
    time = time + dt
    if(myid == 0) print*, 'Time step #', istep, 'Time = ', time
    dpdl(:)     = 0.
    fs(1:nscal) = 0.
    do irk=1,3
      dtrk = sum(rkcoeff(:,irk))*dt
      dtrki = dtrk**(-1)
      do iscal=1,nscal
        s => scalars(iscal)
        call rk_scal(rkcoeff(:,irk),n,nh_v,nh_s,nh_g,dli,l,dzci,dzfi,grid_vol_ratio_f,s%alpha,dt,is_bound,u,v,w, &
                     s%is_forced,s%scalf,s%source,s%fluxo,s%dsdtrko,s%val,s%f)
        call bulk_forcing_s(n,nh_s,s%is_forced,s%f,s%val)
        fs(iscal) = fs(iscal) + s%f
        if(is_impdiff) then
          call solve_helmholtz(n,nh_s,ng,hi,s%arrplan,s%normfft,-0.5*s%alpha*dtrk, &
                               s%lambdaxy,s%a,s%b,s%c,s%rhsb%x,s%rhsb%y,s%rhsb%z,is_bound,s%cbc,['c','c','c'],s%val)
        end if
        call boundp(s%cbc,n,nh_s,nh_g,s%bc,nb,is_bound,dl,dzc,s%val)
      end do
      if(is_bulk_forcing_wall_shear) then
        tauo(:,:,:) = tau(:,:,:)
        call cmpt_wallshear(n,nh_v,nh_g,is_forced,is_bound,l,dli,dzci,dzfi,visc,u,v,w,tau(:,:,1),tau(:,:,2),tau(:,:,3))
      end if
      call rk(rkcoeff(:,irk),n,nh_v,nh_p,nh_g,dli,dzci,dzfi,grid_vol_ratio_c,grid_vol_ratio_f,dt,visc,p, &
              is_forced_rk,velf,bforce,gacc,beta,scalars,dudtrko,dvdtrko,dwdtrko,u,v,w,f)
      if(is_impdiff) then
        alpha = -.5*visc*dtrk
        call solve_helmholtz(n,nh_v,ng,hi,arrplanu,normfftu,alpha, &
                             lambdaxyu,au,bu,cu,rhsbu%x,rhsbu%y,rhsbu%z,is_bound,cbcvel(:,:,1),['f','c','c'],u)
        call solve_helmholtz(n,nh_v,ng,hi,arrplanv,normfftv,alpha, &
                             lambdaxyv,av,bv,cv,rhsbv%x,rhsbv%y,rhsbv%z,is_bound,cbcvel(:,:,2),['c','f','c'],v)
        call solve_helmholtz(n,nh_v,ng,hi,arrplanw,normfftw,alpha, &
                             lambdaxyw,aw,bw,cw,rhsbw%x,rhsbw%y,rhsbw%z,is_bound,cbcvel(:,:,3),['c','c','f'],w)
      end if
      if(is_bulk_forcing_wall_shear) then
        call bulk_forcing_wall_shear(irk,rkcoeff(:,irk),dt,n,nh_v,nh_g,ng,lo,l,dli,dzc,dzci,dzfi,dzci_g,dzfi_g, &
                                     grid_vol_ratio_c,grid_vol_ratio_f,visc,is_bound,is_forced,velf,bforce,tau,tauo,u,v,w,f)
      end if
      dpdl(:) = dpdl(:) + f(:)
      call bounduvw(cbcvel,n,nh_v,nh_g,bcvel,nb,is_bound,dl,dzc,dzf,u,v,w,.false.,-1)
      call fillps(n,nh_v,nh_p,nh_g,dli,dzfi,dtrki,u,v,w,pp)
      call updt_rhs_b(['c','c','c'],cbcpre,n,nh_p,is_bound,rhsbp%x,rhsbp%y,rhsbp%z,pp)
      call solver(n,nh_p,ng,arrplanp,normfftp,lambdaxyp,ap,bp,cp,cbcpre,['c','c','c'],all(cbcpre(:,:) /= 'D'),pp, &
                  is_dtdma_update_p,ap_d,cp_d,.not.is_impdiff)
      call boundp(cbcpre,n,nh_p,nh_g,bcpre,nb,is_bound,dl,dzc,pp)
      call correc(n,nh_v,nh_p,nh_g,dli,dzci,dtrk,pp,u,v,w)
      call bounduvw(cbcvel,n,nh_v,nh_g,bcvel,nb,is_bound,dl,dzc,dzf,u,v,w,.true.,halos_correc(1),halos_correc(2))
      call updatep(n,nh_p,nh_g,dli,dzci,dzfi,alpha,pp,p)
      call boundp(cbcpre,n,nh_p,nh_g,bcpre,nb,is_bound,dl,dzc,p,1)
    end do
    dpdl(:)     = -dpdl(:)*dti
    fs(1:nscal) = fs(1:nscal)*dti
    !
    ! check simulation stopping criteria
    !
    if(stop_type(1)) then ! maximum number of time steps reached
      if(istep >= nstep   ) is_done = is_done.or..true.
    end if
    if(stop_type(2)) then ! maximum simulation time reached
      if(time  >= time_max) is_done = is_done.or..true.
    end if
    if(stop_type(3)) then ! maximum wall-clock time reached
      tw = (MPI_WTIME()-twi)/3600.
      call MPI_ALLREDUCE(MPI_IN_PLACE,tw,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(tw    >= tw_max  ) is_done = is_done.or..true.
    end if
    if(icheck > 0.and.mod(istep,max(icheck,1)) == 0) then
      if(myid == 0) print*, 'Checking stability and divergence...'
      call chkdt(n,nh_v,nh_g,dl,dzci,dzfi,visc,alpha_max,u,v,w,dt_cfl)
      dt = merge(dt_f,min(cfl*dt_cfl,dtmax),dt_f > 0.)
      if(myid == 0) print*, 'dt_cfl = ', dt_cfl, 'dt = ', dt
      dti = 1./dt
      call chkdiv(lo,hi,nh_v,nh_g,l,dli,dzfi,u,v,w,divtot,divmax)
      if(myid == 0) print*, 'Velocity divergence norms: Mean = ', divtot, '| Maximum = ', divmax
      if((divmax > small.and..not.is_mask_divergence_check).or.is_nan(divtot)) then
        if(myid == 0) print*, 'ERROR: maximum divergence is too large.'
        if(myid == 0) print*, 'Aborting...'
        is_done = .true.
        kill = .true.
      end if
    end if
    !
    ! output routines below
    !
    if(is_output_due(istep,iout0d,tout0d,time_start,time)) then
      !allocate(var(4))
      var(1) = 1.*istep
      var(2) = dt
      var(3) = time
      call out0d(trim(datadir)//'time.out',3,var)
      !
      if(any(abs(bforce(:)) > 0.).or.any(abs(dpdl(:)) > 0.)) then
        meanvelu = 0.
        meanvelv = 0.
        meanvelw = 0.
        if(abs(bforce(1)) > 0..or.abs(dpdl(1)) > 0.) then
          call bulk_mean(n,nh_v,nh_g,grid_vol_ratio_f,u,meanvelu)
        end if
        if(abs(bforce(2)) > 0..or.abs(dpdl(2)) > 0.) then
          call bulk_mean(n,nh_v,nh_g,grid_vol_ratio_f,v,meanvelv)
        end if
        if(abs(bforce(3)) > 0..or.abs(dpdl(3)) > 0.) then
          call bulk_mean(n,nh_v,nh_g,grid_vol_ratio_c,w,meanvelw)
        end if
        var(1)   = time
        var(2:4) = bforce(1:3)
        var(5:7) = dpdl(1:3)
        var(8:10) = [meanvelu,meanvelv,meanvelw]
        call out0d(trim(datadir)//'forcing.out',10,var)
      end if
      !
      do iscal=1,nscal
        s => scalars(iscal)
        write(scalnum,'(i3.3)') iscal
        if(s%is_forced.or.abs(s%source) > 0.) then
          meanscal = 0.
          call bulk_mean(n,nh_s,nh_g,grid_vol_ratio_f,s%val,meanscal)
          if(.not.s%is_forced) fs(:) = s%source
          var(1:3) = [time,fs(iscal),meanscal]
          call out0d(trim(datadir)//'forcing_s_'//scalnum//'.out',3,var)
        end if
      end do
    end if
    write(fldnum,'(i7.7)') istep
    if(is_output_due(istep,iout1d,tout1d,time_start,time)) then
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      include 'out1d.h90'
    end if
    if(is_output_due(istep,iout2d,tout2d,time_start,time)) then
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      include 'out2d.h90'
    end if
    if(is_output_due(istep,iout3d,tout3d,time_start,time)) then
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      include 'out3d.h90'
    end if
    if((isave > 0.or.tsave > 0.).and.(.not.kill).and.(is_output_due(istep,isave,tsave,time_start,time).or.is_done)) then
      if(is_overwrite_save.and.nsaves_max <= 0) then
        filename = 'fld'
      else
        filename = 'fld_'//fldnum
        if(is_overwrite_save) then
          if(savecounter >= nsaves_max) savecounter = 0
          savecounter = savecounter + 1
          write(chkptnum,'(i4.4)') savecounter
          filename = 'fld_'//chkptnum
        end if
      end if
      !$acc wait
      !$acc        update self(u,v,w,p)
      !$omp target update from(u,v,w,p)
      do iscal=1,nscal
        !$acc        update self(scalars(iscal)%val)
        !$omp target update from(scalars(iscal)%val)
      end do
      is_save_tmp = trim(io_ext) /= '.bp'
      is_saved = .true.
      do is=1,4+nscal
        fname_save = trim(datadir)//trim(filename)//'_'//trim(c_io_vars(is))//trim(io_ext)
        if(is_save_tmp) fname_save = trim(datadir)//'fld_'//trim(c_io_vars(is))//'.tmp'//trim(io_ext)
        select case(trim(c_io_vars(is)))
        case('u')
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xf_g,yc_g,zc_g,is_written=is_written)
        case('v')
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xc_g,yf_g,zc_g,is_written=is_written)
        case('w')
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xc_g,yc_g,zf_g,is_written=is_written)
        case default
          call load_one('w',trim(fname_save), &
                        MPI_COMM_WORLD,ng,nh_io(:,is),nh_g,lo,hi,io_vars(is)%arr,trim(c_io_vars(is)),time,istep, &
                        xc_g,yc_g,zc_g,is_written=is_written)
        end select
        is_saved = is_saved.and.is_written
      end do
      !
      ! an incomplete checkpoint does not replace the previous one, and its slot is used again by the next one
      !
      if(.not.is_saved.and.is_overwrite_save.and.nsaves_max > 0) savecounter = savecounter - 1
      if(is_saved.and.is_save_tmp) then
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
        if(myid == 0) then
          do is=1,4+nscal
            istat = rename_file(trim(datadir)//'fld_'//trim(c_io_vars(is))//'.tmp'//trim(io_ext), &
                                trim(datadir)//trim(filename)//'_'//trim(c_io_vars(is))//trim(io_ext))
            if(istat /= 0) print*, 'WARNING: could not rename the temporary checkpoint file of ', trim(c_io_vars(is)), '.'
          end do
        end if
      end if
      if(is_saved.and.(.not.is_overwrite_save.or.nsaves_max > 0)) then
        !
        ! fld_*.<ext> -> last checkpoint file (symbolic link)
        !
        do is=1,4+nscal
          call gen_alias(myid,trim(datadir),trim(filename)//'_'//trim(c_io_vars(is))//trim(io_ext), &
                         'fld_'//trim(c_io_vars(is))//trim(io_ext))
        end do
      end if
      if(is_saved.and.is_overwrite_save.and.nsaves_max > 0) then
        var(1) = 1.*istep
        var(2) = time
        var(3) = 1.*savecounter
        call out0d(trim(datadir)//'log_checkpoints.out',3,var)
      end if
      if(is_saved) then
        if(myid == 0) print*, '*** Checkpoint saved at time = ', time, 'time step = ', istep, '. ***'
      else
        if(myid == 0) print*, '*** WARNING: checkpoint not saved at time = ', time, 'time step = ', istep, &
                              ': files not written completely, previous checkpoint kept. ***'
      end if
    end if
    if(is_timing) then
      !$acc wait(1)
      dt12 = MPI_WTIME()-dt12
      call MPI_ALLREDUCE(dt12,dt12av ,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(dt12,dt12min,1,MPI_REAL_RP,MPI_MIN,MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(dt12,dt12max,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(myid == 0) print*, 'Average, minimum & maximum elapsed time: '
      if(myid == 0) print*, dt12av/(1.*product(dims)),dt12min,dt12max
    end if
  end do
  !
  ! clear ffts
  !
  call fftend(arrplanp)
  if(is_impdiff .and. .not.is_impdiff_1d) then
    call fftend(arrplanu)
    call fftend(arrplanv)
    call fftend(arrplanw)
  end if
  if(myid == 0.and.(.not.kill)) print*, '*** Fim ***'
  call decomp_2d_finalize
#if defined(_OPENACC) || defined(_OPENMP)
  call cudecomp_finalize
#endif
  call MPI_FINALIZE(ierr)
  if(kill) error stop
end program cans
