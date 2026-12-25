! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_initmpi
  use mpi
  use decomp_2d
  use decomp_2d_constants, only: D2D_LOG_QUIET
  use mod_common_mpi     , only: myid,ierr,halo,dinfo_dtdma
  use mod_param          , only: ipencil => ipencil_axis,is_poisson_dtdma
  use mod_types
#if defined(_OPENACC) || defined(_OPENMP)
#if   defined(_OPENACC)
  use openacc
#elif defined(_OPENMP)
  use omp_lib
#endif
#if defined(_USE_DIEZDECOMP)
  use diezdecomp
#elif defined(_USE_HIP)
  use hipdecomp
#else
  use cudecomp
#endif
#if defined(_USE_HIP)
  use hipfort, only : cudaGetDevicecount => hipGetDevicecount, &
                      cudaSetDevice      => hipSetDevice
#endif
#endif
  !@cuf use cudafor, only: cudaGetDeviceCount,cudaSetDevice
#if defined(_OPENACC) || defined(_OPENMP)
  use mod_common_cudecomp, only: cudecomp_real_rp, &
                                 ch => handle,gd => gd_halo,gd_poi,gd_poi_io, &
                                 ap_x,ap_y,ap_z,ap_x_poi,ap_y_poi,ap_z_poi, &
                                 gd_dtdma,ap_y_dtdma,ap_z_dtdma
  use mod_param, only: cudecomp_t_comm_backend     ,cudecomp_h_comm_backend    , &
                       cudecomp_is_t_comm_autotune ,cudecomp_is_h_comm_autotune, &
                       cudecomp_is_t_enable_nccl   ,cudecomp_is_h_enable_nccl  , &
                       cudecomp_is_t_enable_nvshmem,cudecomp_is_h_enable_nvshmem
#endif
  implicit none
  private
  public initmpi
#if (defined(_OPENACC) || defined(_OPENMP)) && !defined(_USE_DIEZDECOMP)
  integer, parameter :: CUDECOMP_RANK_NULL = -1
#endif
  contains
  subroutine initmpi(ng,dims,bc,nh_max,lo,hi,n,n_x_fft,n_y_fft,lo_z,hi_z,n_z,nb,is_bound)
    implicit none
    integer, intent(in   ), dimension(3) :: ng
    integer, intent(inout), dimension(2) :: dims
    character(len=1), intent(in), dimension(0:1,3) :: bc
    integer, intent(in   )                         :: nh_max
    integer, intent(out), dimension(3    ) :: lo,hi,n,n_x_fft,n_y_fft,lo_z,hi_z,n_z
    integer, intent(out), dimension(0:1,3) :: nb
    logical, intent(out), dimension(0:1,3) :: is_bound
    logical, dimension(3) :: periods
    integer :: l,nh,ipencil_t(2),nrank
#if defined(_OPENACC) || defined(_OPENMP)
#if defined(_OPENACC)
    integer(acc_device_kind) :: dev_type
#endif
    integer :: local_comm,mydev,ndev
    integer :: istat
#if !defined(_USE_DIEZDECOMP)
    type(cudecompGridDescConfig)          :: conf,conf_poi,conf_poi_io
    type(cudecompGridDescConfig)          :: conf_dtdma
    type(cudecompGridDescAutotuneOptions) :: atune_conf
#else
    logical :: is_axis_contiguous(3)
#endif
#else
    integer :: comm_cart
#endif
    !
    periods(:) = .false.
    where(bc(0,:)//bc(1,:) == 'PP') periods(:) = .true.
    !
    ! automatic processor grid with a single grid cell along one direction,
    ! which cannot be partitioned in any of the pencil orientations
    !
    if(all(dims(:) == 0).and.any(ng(:) == 1)) then
      call MPI_COMM_SIZE(MPI_COMM_WORLD,nrank,ierr)
      if(     ng(1) == 1) then
        dims(:) = [1,nrank]
      else if(ng(3) == 1) then
        dims(:) = [nrank,1]
      else
        dims(:) = [1,1] ! one grid cell along y: single task
      end if
    end if
    !
#if defined(_OPENACC) || defined(_OPENMP)
    call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,local_comm,ierr)
    call MPI_COMM_RANK(local_comm,mydev,ierr)
    istat = cudaGetDeviceCount(ndev)      ! may be tweaked with environment variable CUDA_VISIBLE_DEVICES
    mydev = mod(mydev,ndev)
#if defined(_OPENMP)
    call omp_set_default_device(mydev)
#endif
    istat = cudaSetDevice(mydev)
    if(istat /= 0) print*,'MPI rank: ',myid,' error assigning GPU: ',mydev
#if defined(_OPENACC)
    dev_type = acc_get_device_type()
    call acc_set_device_num(mydev,dev_type)
    call acc_init(dev_type)
#endif
    !
#if !defined(_USE_DIEZDECOMP)
    istat = cudecompInit(ch,MPI_COMM_WORLD)
    !
    ! setup descriptor for the Poisson solver
    !
    istat = cudecompGridDescConfigSetDefaults(conf)
    conf%transpose_comm_backend = cudecomp_t_comm_backend
    conf%transpose_axis_contiguous(:) = [.true.,.true.,.false.]
    conf%gdims(:)      = [2*(ng(1)/2+1),2*(ng(2)/2+1),ng(3)]
    conf%gdims_dist(:) = ng(:)
    conf%pdims(:)      = dims(:)
    istat = cudecompGridDescAutotuneOptionsSetDefaults(atune_conf)
    if(rp == dp) then
      cudecomp_real_rp = CUDECOMP_DOUBLE
    else
      cudecomp_real_rp = CUDECOMP_FLOAT
    end if
    atune_conf%dtype = cudecomp_real_rp
    atune_conf%grid_mode = CUDECOMP_AUTOTUNE_GRID_TRANSPOSE
    atune_conf%autotune_transpose_backend = cudecomp_is_t_comm_autotune
    atune_conf%disable_nccl_backends    = .not.cudecomp_is_t_enable_nccl
    atune_conf%disable_nvshmem_backends = .not.cudecomp_is_t_enable_nvshmem
    atune_conf%skip_threshold = 0.9
    select case(ipencil)
    case(1)
      atune_conf%transpose_op_weights(1) = 1. ! multiplier for X-to-Y transpose timings
      atune_conf%transpose_op_weights(2) = 1. ! multiplier for Y-to-Z transpose timings
      atune_conf%transpose_op_weights(3) = 1. ! multiplier for Z-to-Y transpose timings
      atune_conf%transpose_op_weights(4) = 1. ! multiplier for Y-to-X transpose timings
    case(2)
      atune_conf%transpose_op_weights(1) = 2. ! multiplier for X-to-Y transpose timings
      atune_conf%transpose_op_weights(2) = 1. ! multiplier for Y-to-Z transpose timings
      atune_conf%transpose_op_weights(3) = 1. ! multiplier for Z-to-Y transpose timings
      atune_conf%transpose_op_weights(4) = 2. ! multiplier for Y-to-X transpose timings
    case(3)
      atune_conf%transpose_op_weights(1) = 2. ! multiplier for X-to-Y transpose timings
      atune_conf%transpose_op_weights(2) = 2. ! multiplier for Y-to-Z transpose timings
      atune_conf%transpose_op_weights(3) = 2. ! multiplier for Z-to-Y transpose timings
      atune_conf%transpose_op_weights(4) = 2. ! multiplier for Y-to-X transpose timings
    end select
    if(is_poisson_dtdma) then
      atune_conf%transpose_op_weights(2) = atune_conf%transpose_op_weights(2) - 1.
      atune_conf%transpose_op_weights(3) = atune_conf%transpose_op_weights(3) - 1.
    end if
    !
    ! autotune for larger systems
    !
    istat = cudecompGridDescCreate(ch,gd_poi,conf,atune_conf)
    conf_poi = conf
    conf_poi_io = conf
    conf_poi_io%transpose_axis_contiguous(:) = .true.
    conf_poi_io%transpose_axis_contiguous(ipencil) = .false.
    conf_poi_io%gdims(:) = ng(:)
    istat = cudecompGridDescCreate(ch,gd_poi_io,conf_poi_io)
    dims(:) = conf%pdims(:)
    if(is_poisson_dtdma) then
      istat = cudecompGridDescConfigSetDefaults(conf_dtdma)
      conf_dtdma%transpose_comm_backend = conf_poi%transpose_comm_backend
      conf_dtdma%transpose_axis_contiguous(:) = .false.
      conf_dtdma%gdims(:) = [ng(1),ng(2),2*dims(2)]
      conf_dtdma%pdims(:) = dims(:)
      istat = cudecompGridDescCreate(ch,gd_dtdma,conf_dtdma)
    end if
    !
    ! setup descriptor for halo exchanges
    !
    istat = cudecompGridDescConfigSetDefaults(conf)
    conf%gdims(:) = ng(:)
    conf%pdims(:) = dims(:)
    conf%halo_comm_backend = cudecomp_h_comm_backend
    conf%transpose_axis_contiguous(:) = .false.
    istat = cudecompGridDescAutotuneOptionsSetDefaults(atune_conf)
    atune_conf%halo_extents(:) = min(nh_max,ng(:)) ! (narrower along a direction of fewer cells, not split among tasks)
    atune_conf%halo_periods(:) = periods(:)
    atune_conf%halo_axis = ipencil ! pencils of the halo exchanges
    atune_conf%dtype = cudecomp_real_rp
    atune_conf%autotune_halo_backend = cudecomp_is_h_comm_autotune
    atune_conf%disable_nccl_backends    = .not.cudecomp_is_h_enable_nccl
    atune_conf%disable_nvshmem_backends = .not.cudecomp_is_h_enable_nvshmem
    if(all(conf_poi%transpose_comm_backend /= [CUDECOMP_TRANSPOSE_COMM_NVSHMEM, &
                                               CUDECOMP_TRANSPOSE_COMM_NVSHMEM_PL &
#if !defined(_USE_HIP)
                                             , CUDECOMP_TRANSPOSE_COMM_NVSHMEM_SM &
#endif
                                               ])) then
      !
      ! disable NVSHMEM halo backend autotuning when NVSHMEM is NOT used for transposes
      !
      atune_conf%disable_nvshmem_backends = .true.
    end if
    istat = cudecompGridDescCreate(ch,gd,conf,atune_conf)
#else
    call diezdecompGridDescCreate(gd    ,dims,ng                                 ,ng,[.false.,.false.,.false.],periods,ipencil)
    call diezdecompGridDescCreate(gd_poi,dims,[2*(ng(1)/2+1),2*(ng(2)/2+1),ng(3)],ng,[.true. ,.true. ,.false.],periods,ipencil)
    !
    ! tweak MPI buffer order by Rafael Diez to improve performance
    !
    gd_poi%abs_reorder(:,:,0) = 1
    gd_poi%abs_reorder(:,:,1) = 0
    gd_poi%abs_reorder(:,:,2) = 2
    if(is_poisson_dtdma) then
      call diezDecompGridDescCreate(gd_dtdma,dims,[ng(1),ng(2),2*dims(2)],[ng(1),ng(2),2*dims(2)], &
                                    [.false.,.false.,.false.],periods,ipencil)
    end if
    is_axis_contiguous(:) = .true.; is_axis_contiguous(ipencil) = .false.
    call diezdecompGridDescCreate(gd_poi_io,dims,ng,ng,is_axis_contiguous,periods,ipencil)
#endif
#endif
    decomp_log = D2D_LOG_QUIET
    call decomp_2d_init(ng(1),ng(2),ng(3),dims(1),dims(2),periods)
    if(is_poisson_dtdma) then
      call decomp_info_init(ng(1),ng(2),2*dims(2),dinfo_dtdma)
    end if
    ipencil_t(:) = pack([1,2,3],[1,2,3] /= ipencil)
    is_bound(:,:) = .false.
#if defined(_OPENACC) || defined(_OPENMP)
    !
    ! fetch lo(:), hi(:), n(:) and n_z(:) from cuDecomp (should match the modified 2decomp one)
    !
    istat = cudecompGetPencilInfo(ch,gd    ,ap_x    ,1)
    istat = cudecompGetPencilInfo(ch,gd    ,ap_y    ,2)
    istat = cudecompGetPencilInfo(ch,gd    ,ap_z    ,3)
    istat = cudecompGetPencilInfo(ch,gd_poi,ap_x_poi,1)
    istat = cudecompGetPencilInfo(ch,gd_poi,ap_y_poi,2)
    istat = cudecompGetPencilInfo(ch,gd_poi,ap_z_poi,3)
    if(is_poisson_dtdma) then
      ap_z  = ap_y
      istat = cudecompGetPencilInfo(ch,gd_dtdma,ap_y_dtdma,2)
      istat = cudecompGetPencilInfo(ch,gd_dtdma,ap_z_dtdma,3)
    end if
    select case(ipencil)
    case(1)
      lo(:) = ap_x%lo(:)
      hi(:) = ap_x%hi(:)
    case(2)
      lo(:) = ap_y%lo(:)
      hi(:) = ap_y%hi(:)
    case(3)
      lo(:) = ap_z%lo(:)
      hi(:) = ap_z%hi(:)
    end select
    n(:)       = hi(:)-lo(:)+1
    n_x_fft(:) = ap_x_poi%shape(:)
    n_y_fft(:) = ap_y_poi%shape(:)
    lo_z(:)    = ap_z%lo(:)
    hi_z(:)    = ap_z%hi(:)
    n_z(:)     = ap_z%shape(:)
    nb(:,ipencil) = CUDECOMP_RANK_NULL
    associate(ip_t => ipencil_t)
      istat = cudecompGetShiftedRank(ch,gd,ipencil,ip_t(1),-1,periods(ip_t(1)),nb(0,ip_t(1)))
      istat = cudecompGetShiftedRank(ch,gd,ipencil,ip_t(1), 1,periods(ip_t(1)),nb(1,ip_t(1)))
      istat = cudecompGetShiftedRank(ch,gd,ipencil,ip_t(2),-1,periods(ip_t(2)),nb(0,ip_t(2)))
      istat = cudecompGetShiftedRank(ch,gd,ipencil,ip_t(2), 1,periods(ip_t(2)),nb(1,ip_t(2)))
    end associate
    where(nb(:,:) == CUDECOMP_RANK_NULL) is_bound(:,:) = .true.
#else
    select case(ipencil)
    case(1)
      lo(:) = xstart(:)
      hi(:) = xend(:)
      comm_cart = DECOMP_2D_COMM_CART_X
    case(2)
      lo(:) = ystart(:)
      hi(:) = yend(:)
      comm_cart = DECOMP_2D_COMM_CART_Y
    case(3)
      lo(:) = zstart(:)
      hi(:) = zend(:)
      comm_cart = DECOMP_2D_COMM_CART_Z
    end select
    n(:)       = hi(:)-lo(:)+1
    n_x_fft(:) = xsize(:)
    n_y_fft(:) = ysize(:)
    if(.not.is_poisson_dtdma) then
      lo_z(:) = zstart(:)
      hi_z(:) = zend(:)
      n_z(:)  = zsize(:)
    else
      lo_z(:) = ystart(:)
      hi_z(:) = yend(:)
      n_z(:)  = ysize(:)
    end if
    allocate(halo(3,nh_max))
    do nh=1,nh_max
      do l=1,3
        call makehalo(l,nh,n(:),halo(l,nh))
      end do
    end do
    nb(:,ipencil) = MPI_PROC_NULL
    call MPI_CART_SHIFT(comm_cart,0,1,nb(0,ipencil_t(1)),nb(1,ipencil_t(1)),ierr)
    call MPI_CART_SHIFT(comm_cart,1,1,nb(0,ipencil_t(2)),nb(1,ipencil_t(2)),ierr)
    where(nb(:,:) == MPI_PROC_NULL) is_bound(:,:) = .true.
#endif
#if defined(_OPENACC) || defined(_OPENMP)
    if(is_poisson_dtdma) then
      !
      ! generate global coefficient arrays a(1:ng(3)), b(1:ng(3)), c(1:ng(3)) under initsolver
      !
      lo_z(3) = 1
      hi_z(3) = ng(3)
      n_z(3)  = hi_z(3)-lo_z(3)+1
    end if
#endif
  end subroutine initmpi
  !
  subroutine makehalo(idir,nh,n,halo)
    implicit none
    integer, intent(in ) :: idir,nh
    integer, intent(in ), dimension(3) :: n
    integer, intent(out) :: halo
    integer, dimension(3) :: nn,nn_halo
    nn(:) = n(:) + 2*nh
    nn_halo(:) = nn(:); nn_halo(idir) = nh
    call MPI_TYPE_CREATE_SUBARRAY(3,nn,nn_halo,[0,0,0],MPI_ORDER_FORTRAN,MPI_REAL_RP,halo,ierr)
    call MPI_TYPE_COMMIT(halo,ierr)
  end subroutine makehalo
end module mod_initmpi
