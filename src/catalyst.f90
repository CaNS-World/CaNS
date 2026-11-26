! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_catalyst
  !
  ! in situ visualization with ParaView Catalyst (Catalyst 2 API)
  !
  ! the data of each call of the Catalyst pipeline is collected in one Conduit node:
  ! `catalyst_begin_step` creates it, `catalyst_visu_1d/2d/3d` add profiles, planar slices and
  ! structured subsets of fields to it, and `catalyst_end_step` passes it to Catalyst and frees it
  !
  ! each field is defined at the points of a rectilinear mesh (Conduit Mesh Blueprint) in a Catalyst
  ! channel, to which every task contributes its own part of the data (possibly empty); note that
  ! Catalyst calls are collective, so all tasks must send the same channels and fields
  !
#if defined(_USE_CATALYST)
  use, intrinsic :: iso_c_binding, only: c_ptr,c_null_ptr,c_size_t,c_int32_t,c_int64_t,c_double
  use mpi
  use catalyst_api
  use catalyst_conduit
  use mod_common_mpi, only: myid,ierr
  use mod_load      , only: subset_get_local_extents
  use mod_output    , only: profile1d
  use mod_types
  implicit none
  private
  public :: catalyst_init,catalyst_begin_step,catalyst_end_step,catalyst_finalize, &
            catalyst_visu_1d,catalyst_visu_2d,catalyst_visu_3d
  type(c_ptr) :: node_step = c_null_ptr
contains
  subroutine catalyst_init(scripts,is_live)
    !
    ! initializes Catalyst with analysis scripts, e.g. ParaView Python pipelines (blank entries are ignored);
    ! if `is_live`, the scripts get the argument `--live` (see `paraview.catalyst.get_args()`), which they
    ! can use to enable Catalyst Live
    !
    implicit none
    character(len=*), intent(in), dimension(:) :: scripts
    logical         , intent(in)               :: is_live
    type(c_ptr) :: node,args
    integer(kind(catalyst_status_ok)) :: istatus
    character(len=16) :: cnum
    logical :: is_script
    integer :: i
    !
    node = catalyst_conduit_node_create()
    do i=1,size(scripts)
      if(len_trim(scripts(i)) == 0) cycle
      inquire(file=trim(scripts(i)),exist=is_script)
      if(.not.is_script) then
        if(myid == 0) print*, 'ERROR: Catalyst script `', trim(scripts(i)), '` not found.'
        if(myid == 0) print*, 'Aborting...'
        call MPI_FINALIZE(ierr)
        error stop
      end if
      write(cnum,'(i0)') i
      call catalyst_conduit_node_set_path_char8_str(node,'catalyst/scripts/script'//trim(cnum)//'/filename',trim(scripts(i)))
      if(is_live) then
        args = catalyst_conduit_node_fetch(node,'catalyst/scripts/script'//trim(cnum)//'/args')
        call catalyst_conduit_node_set_char8_str(catalyst_conduit_node_append(args),'--live')
      end if
    end do
    call catalyst_conduit_node_set_path_int32(node,'catalyst/mpi_comm',int(MPI_COMM_WORLD,c_int32_t))
    istatus = c_catalyst_initialize(node)
    call catalyst_conduit_node_destroy(node)
    if(istatus /= catalyst_status_ok) then
      if(myid == 0) print*, 'ERROR: Catalyst initialization failed with status ', istatus, '.'
      if(myid == 0) print*, 'Aborting...'
      call MPI_FINALIZE(ierr)
      error stop
    end if
    do i=1,size(scripts)
      if(len_trim(scripts(i)) > 0 .and. myid == 0) &
        print*, '*** Catalyst initialized with script `', trim(scripts(i)), '` ***'
    end do
  end subroutine catalyst_init
  !
  subroutine catalyst_begin_step(time,istep)
    !
    ! starts the data of a new call of the Catalyst pipeline
    !
    implicit none
    real(rp), intent(in) :: time
    integer , intent(in) :: istep
    !
    node_step = catalyst_conduit_node_create()
    call catalyst_conduit_node_set_path_int64(  node_step,'catalyst/state/timestep',int(istep,c_int64_t))
    call catalyst_conduit_node_set_path_float64(node_step,'catalyst/state/time'    ,real(time,c_double))
  end subroutine catalyst_begin_step
  !
  subroutine catalyst_end_step()
    !
    ! executes the Catalyst pipeline with the data gathered since `catalyst_begin_step`
    !
    implicit none
    integer(kind(catalyst_status_ok)) :: istatus
    !
    istatus = c_catalyst_execute(node_step)
    if(istatus /= catalyst_status_ok) &
      print*, 'WARNING: Catalyst execution failed on task ', myid, ' with status ', istatus, '.'
    call catalyst_conduit_node_destroy(node_step)
    node_step = c_null_ptr
  end subroutine catalyst_end_step
  !
  subroutine catalyst_finalize()
    implicit none
    type(c_ptr) :: node
    integer(kind(catalyst_status_ok)) :: istatus
    !
    node = catalyst_conduit_node_create()
    istatus = c_catalyst_finalize(node)
    call catalyst_conduit_node_destroy(node)
    if(istatus /= catalyst_status_ok) &
      print*, 'WARNING: Catalyst finalization failed on task ', myid, ' with status ', istatus, '.'
  end subroutine catalyst_finalize
  !
  subroutine catalyst_visu_1d(channel,varname,ng,nh,nh_g,lo,hi,idir,l,dl,z_g,dz,p)
    !
    ! adds the profile of a scalar field averaged over two domain directions to the data of the
    ! current Catalyst call, as a field on a 1D mesh; task 0 sends the whole profile
    !
    ! channel -> name of the Catalyst channel; the fields of a channel share its mesh
    ! varname -> name of the field
    ! the other arguments are the same as in `out1d`
    !
    implicit none
    character(len=*), intent(in) :: channel,varname
    integer , intent(in), dimension(3) :: ng,lo,hi
    integer , intent(in)               :: nh,nh_g
    integer , intent(in) :: idir
    real(rp), intent(in), dimension(3) :: l,dl
    real(rp), intent(in), dimension(1-nh_g:) :: z_g
    real(rp), intent(in), dimension(lo(3)-nh_g:) :: dz
    real(rp), intent(in), dimension(lo(1)-nh:,lo(2)-nh:,lo(3)-nh:) :: p
    real(rp), allocatable, dimension(:) :: x1d,p1d
    integer :: n
    !
    call profile1d(ng,nh,nh_g,lo,hi,idir,l,dl,z_g,dz,p,x1d,p1d)
    n = merge(ng(idir),0,myid == 0)
    call add_field(channel,varname,p1d(1:n),x1d(1:n))
  end subroutine catalyst_visu_1d
  !
  subroutine catalyst_visu_2d(channel,varname,ng,nh,nh_g,lo,hi,inorm,islice,p,x_g,y_g,z_g)
    !
    ! adds a planar slice of a scalar field to the data of the current Catalyst call
    !
    ! channel -> name of the Catalyst channel; the fields of a channel share its mesh
    ! varname -> name of the field
    ! inorm   -> plane is perpendicular to direction inorm (1,2,3)
    ! islice  -> plane is of constant index islice in direction inorm
    ! the other arguments are the same as in `catalyst_visu_3d`
    !
    implicit none
    character(len=*), intent(in) :: channel,varname
    integer , intent(in), dimension(3) :: ng,nh,lo,hi
    integer , intent(in)               :: nh_g
    integer , intent(in)               :: inorm,islice
    real(rp), intent(in), dimension(lo(1)-nh(1):,lo(2)-nh(2):,lo(3)-nh(3):) :: p
    real(rp), intent(in), dimension(1-nh_g:) :: x_g,y_g,z_g
    integer , dimension(3) :: lo_out,hi_out
    !
    lo_out(:) = 1
    hi_out(:) = ng(:)
    lo_out(inorm) = islice
    hi_out(inorm) = islice
    call catalyst_visu_3d(channel,varname,ng,nh,nh_g,lo,hi,lo_out,hi_out,[1,1,1],p,x_g,y_g,z_g)
  end subroutine catalyst_visu_2d
  !
  subroutine catalyst_visu_3d(channel,varname,ng,nh,nh_g,lo,hi,lo_out,hi_out,nskip,p,x_g,y_g,z_g)
    !
    ! adds a structured subset of a scalar field to the data of the current Catalyst call
    !
    ! channel       -> name of the Catalyst channel; the fields of a channel share its mesh
    ! varname       -> name of the field
    ! ng            -> global domain sizes
    ! nh            -> halo extents of the field
    ! nh_g          -> halo width of the global coordinate arrays
    ! lo,hi         -> local interior ownership in global indices
    ! lo_out,hi_out -> first and last global points of the subset in each direction
    ! nskip         -> step size with which the grid points are sent
    ! p             -> 3D input scalar field
    ! x_g,y_g,z_g   -> global coordinate arrays of the field
    !
    implicit none
    character(len=*), intent(in) :: channel,varname
    integer , intent(in), dimension(3) :: ng,nh,lo,hi,lo_out,hi_out,nskip
    integer , intent(in)               :: nh_g
    real(rp), intent(in), dimension(lo(1)-nh(1):,lo(2)-nh(2):,lo(3)-nh(3):) :: p
    real(rp), intent(in), dimension(1-nh_g:) :: x_g,y_g,z_g
    integer , dimension(3) :: lo_s,hi_s,n_s,lo_pack
    !
    ! local part of the subset, extended by the upper halo point when it belongs to the subset,
    ! so that the parts of neighboring tasks join without gaps; a task holding no part of the
    ! subset contributes a mesh without points
    !
    call subset_get_local_extents(lo,hi,lo_out,hi_out,nskip,lo_s,hi_s,n_s,lo_pack)
    if(any(n_s(:) == 0)) then
      hi_s(:) = lo_s(:)-1
    else
      where(hi_s(:)+nskip(:) == hi(:)+1 .and. hi(:) < hi_out(:) .and. nh(:) > 0) hi_s(:) = hi(:)+1
    end if
    call add_field(channel,varname, &
                   pack(p(lo_s(1):hi_s(1):nskip(1),lo_s(2):hi_s(2):nskip(2),lo_s(3):hi_s(3):nskip(3)),.true.), &
                   x_g(lo_s(1):hi_s(1):nskip(1)),y_g(lo_s(2):hi_s(2):nskip(2)),z_g(lo_s(3):hi_s(3):nskip(3)))
  end subroutine catalyst_visu_3d
  !
  subroutine add_field(channel,varname,var,x,y,z)
    !
    ! adds a field, defined at the points of a rectilinear mesh with coordinates x(,y,z), to a channel
    !
    implicit none
    character(len=*), intent(in) :: channel,varname
    real(rp), intent(in), dimension(:) :: var,x
    real(rp), intent(in), dimension(:), optional :: y,z
    character(len=:), allocatable :: path
    !
    path = 'catalyst/channels/'//trim(channel)
    call catalyst_conduit_node_set_path_char8_str(node_step,path//'/type','mesh')
    path = path//'/data'
    call catalyst_conduit_node_set_path_char8_str(node_step,path//'/coordsets/coords/type','rectilinear')
    call set_path_rp(path//'/coordsets/coords/values/x',x)
    if(present(y)) call set_path_rp(path//'/coordsets/coords/values/y',y)
    if(present(z)) call set_path_rp(path//'/coordsets/coords/values/z',z)
    call catalyst_conduit_node_set_path_char8_str(node_step,path//'/topologies/mesh/type','rectilinear')
    call catalyst_conduit_node_set_path_char8_str(node_step,path//'/topologies/mesh/coordset','coords')
    path = path//'/fields/'//trim(varname)
    call catalyst_conduit_node_set_path_char8_str(node_step,path//'/association','vertex')
    call catalyst_conduit_node_set_path_char8_str(node_step,path//'/topology','mesh')
    call set_path_rp(path//'/values',var)
  end subroutine add_field
  !
  subroutine set_path_rp(path,var)
    !
    ! copies a real array to a path of the Conduit node of the current Catalyst call
    !
    implicit none
    character(len=*), intent(in) :: path
    real(rp)        , intent(in), dimension(:) :: var
#if !defined(_SINGLE_PRECISION)
    call catalyst_conduit_node_set_path_float64_ptr(node_step,path,var,int(size(var),c_size_t))
#else
    call catalyst_conduit_node_set_path_float32_ptr(node_step,path,var,int(size(var),c_size_t))
#endif
  end subroutine set_path_rp
#endif
end module mod_catalyst
