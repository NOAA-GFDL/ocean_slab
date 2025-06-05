module ocean_grids_mod
!
!<CONTACT EMAIL="Matthew.Harrison@noaa.gov"> M.J. Harrison 
!</CONTACT>
!
!<CONTACT EMAIL="Seth.Underwood@noaa.gov"> S. Underwood 
!</CONTACT>
!
!<CONTACT EMAIL="Zhi.Liang@noaa.gov"> Zhi Liang 
!</CONTACT>
!
! <REVIEWER EMAIL="">
! </REVIEWER>
!
!<OVERVIEW>
! Set up the ocean model grid spacing 
!</OVERVIEW>
!
!<DESCRIPTION>
! This module sets up the ocean model grid based on information read in 
! from the grid_spec.nc file. It translates the generic names from the 
! grid_spec.nc file to the names used by the mixed layer ocean. 
!</DESCRIPTION>
!
!<NAMELIST NAME="ocean_grids_nml">
!  <DATA NAME="debug_grid" TYPE="logical">
!  For debugging. Note that most of the debugging stuff 
!  has been removed, but keep flag around in case need in future.
!  </DATA> 
!  <DATA NAME="verbose_init" TYPE="logical">
!  Prints out lots of initial checksums.  Useful to have on, so 
!  defaulted to true. 
!   </DATA> 
! </NAMELIST>
!
use fms_mod,           only: input_nml_file, mpp_pe, mpp_root_pe, mpp_npes, &
                            write_version_number, stdlog, stdout, check_nml_error, &
                            error_mesg, NOTE, WARNING, FATAL
use mpp_domains_mod, only: mpp_create_super_grid_domain
use mpp_domains_mod, only: mpp_define_domains
use mpp_domains_mod, only: mpp_update_domains, domain2D, mpp_global_field
use mpp_domains_mod, only: mpp_get_compute_domain, mpp_get_data_domain
use mpp_domains_mod, only: mpp_define_io_domain, mpp_copy_domain

use diag_output_mod,   only: get_diag_global_att, set_diag_global_att

use fms2_io_mod,       only: read_data, variable_exists, close_file, FmsNetcdfFile_t, open_file, FmsNetcdfDomainFile_t
use fms2_io_mod,       only: get_variable_size
  use fms2_io_mod,     only: get_variable_dimension_names, register_axis, register_field
use mosaic2_mod,       only: get_mosaic_ntiles, get_mosaic_ncontacts
use mosaic2_mod,       only: calc_mosaic_grid_area, get_mosaic_contact
use mpp_mod,           only: mpp_get_current_pelist, mpp_error
implicit none

private

public ocean_grids_init
public set_ocean_grid_size
public set_ocean_hgrid_arrays


character(len=128), parameter :: version = '$Id$'
character(len=128), parameter :: tagname = '$Name$'

logical :: module_is_initialized = .FALSE.

!mosaic         
integer             :: grid_version 
integer, parameter  :: VERSION_0 = 0  ! grid file with field geolon_c
integer, parameter  :: VERSION_1 = 1  ! grid file with field x_C
integer, parameter  :: VERSION_2 = 2  ! mosaic file

! nml variables 
logical :: debug_this_module = .false.
logical :: verbose_init = .false.

! Grid variables
character(len=256) :: name
integer :: grid_ni, grid_nj
logical :: tripolar, mosaic

!type(ocean_grid_type) :: Grid

namelist /ocean_grids_nml/ debug_this_module, verbose_init

! grid file name
character(len=256) :: ocean_hgrid        ! will be set in set_ocean_grid_size
character(len=256) :: ocean_vgrid = 'INPUT/ocean_vgrid.nc'

contains

!#######################################################################
! <SUBROUTINE NAME="ocean_grids_init">
!
! <DESCRIPTION>
! Initialize the grids module. 
! </DESCRIPTION>
!
subroutine ocean_grids_init(debug)

  logical, intent(in), optional :: debug
  integer                       :: io, ierr
  integer                       :: unit ! needed for writes to stdlog or stdout on DOE systems
  if ( module_is_initialized ) then
    call mpp_error(FATAL, '==>Error from ocean_grids_mod (ocean_grids_init): module has been initialized')
  endif 

  module_is_initialized = .TRUE.

  call write_version_number( version, tagname )

  if (PRESENT(debug)) debug_this_module = debug

  ! provide for namelist over-ride of defaults 
  read (input_nml_file, nml=ocean_grids_nml, iostat=io)
  ierr = check_nml_error(io, 'ocean_grids_nml')

end subroutine ocean_grids_init
! </SUBROUTINE> NAME="ocean_grids_init"


!#######################################################################
! <SUBROUTINE NAME="set_ocean_grid_size">
!
! <DESCRIPTION>
! Set the ocean grid size.  Model expects the grid specification file
! to be called grid_spec.nc.  
! </DESCRIPTION>
!
subroutine set_ocean_grid_size(ni,nj,grid_file, grid_name)

  character(len=*),      intent(in), optional :: grid_file
  character(len=*),      intent(in), optional :: grid_name
  integer, intent(inout)                      :: ni, nj
  
  integer                                   :: siz(4)
  integer                                   :: m
  integer                                   :: nx(1), ny(1)
  integer                                   :: ntiles, ncontacts
  integer, dimension(2)                     :: tile1, tile2
  integer, dimension(2)                     :: istart1, iend1, jstart1, jend1
  integer, dimension(2)                     :: istart2, iend2, jstart2, jend2
  character(len=256)                        :: grd_file, ocean_mosaic, attvalue
  type(FmsNetcdfFile_t), target       :: grid_fileobj !< Fms2_io fileobj
  type(FmsNetcdfFile_t), pointer      :: ocean_mosaic_fileobj !< Fms2_io fileobj
  type(FmsNetcdfFile_t), pointer      :: ocean_hgrid_fileobj=>null() !< Fms2_io fileobj
  integer, dimension(:), allocatable  :: pes !> Current pelist
  integer                             :: dims(4), im, jm
  logical                             ::  x_cyclic           ! x boundary condition
  logical                             ::  tripolar_grid      ! y boundary condition
  logical                             :: coupler_mosaic
  integer                             :: is, ie, js, je 

  
  grid_ni=0 ; grid_nj=0 
  mosaic = .false.
  grd_file = "INPUT/grid_spec.nc"
  if(present(grid_file)) grd_file = grid_file
  
  coupler_mosaic = .false.
  allocate(pes(mpp_npes()))
  call mpp_get_current_pelist(pes)
  !
  !  Determine if the grid is mosaic file
  !
  if(open_file(grid_fileobj, grd_file, 'read' ) .and. (variable_exists(grid_fileobj, "ocn_mosaic_file") .or. variable_exists(grid_fileobj, "gridfiles"))) then
     if ( mpp_pe().EQ.mpp_root_pe() ) write(stdout(),*) '==>Note from ocean_grids_mod(set_ocean_grid_size): read grid from mosaic version grid'
     grid_version = VERSION_2
     mosaic = .true.
     if(  variable_exists(grid_fileobj, "ocn_mosaic_file")) then ! coupler mosaic
        coupler_mosaic = .true.
        call read_data(grid_fileobj, "ocn_mosaic_file", ocean_mosaic)
        ocean_mosaic = "INPUT/"//trim(ocean_mosaic)
        allocate(ocean_mosaic_fileobj)
        if ( .not. open_file(ocean_mosaic_fileobj, ocean_mosaic, "read", pelist=pes)) then
           call mpp_error(FATAL, 'set_ice_grid: error opening '//trim(ocean_mosaic))
        endif        
     else
        ocean_mosaic = trim(grd_file)
        ocean_mosaic_fileobj => grid_fileobj
     end if
     ntiles = get_mosaic_ntiles(ocean_mosaic_fileobj)
     if(ntiles .NE. 1) call mpp_error(FATAL, '==>Error from ocean_grids_mod(set_ocean_grid_size): '//&
                   'ntiles should be 1 for ocean mosaic, contact developer')
! Notify diag_manager of mosaic grid

     call set_diag_global_att ('ocean','mosaic','1')
     call read_data(ocean_mosaic_fileobj, "gridfiles", ocean_hgrid)
     ocean_hgrid = 'INPUT/'//trim(ocean_hgrid)
     allocate(ocean_hgrid_fileobj)	
     if ( .not. open_file(ocean_hgrid_fileobj, ocean_hgrid, "read", pelist=pes)) then	
        call mpp_error(FATAL, 'set_ocn_grid: error opening '//trim(ocean_hgrid))
     endif

     call get_variable_size(ocean_hgrid_fileobj, 'x', siz(1:2))

     grid_ni = siz(1)/2 
     grid_nj = siz(2)/2 
  else
     call mpp_error(FATAL, '==>Error from ocean_grids_mod(set_ocean_grid_size): '//&
                     'ocn_mosaic_file or gridfiles does not exist in file ' //trim(grd_file))
  endif

  if (grid_ni == 0 .or. grid_nj == 0 ) then
     if ( mpp_pe().EQ.mpp_root_pe() ) write(stdout(),*) '==>Error reading grid information from ',trim(grd_file),'. Make sure file exists'
     call mpp_error(FATAL,'==>Error reading grid information from grid file.  Are you sure file exists?')
  endif

  tripolar=.false.


  if(grid_version == VERSION_2) then
       if(variable_exists(ocean_mosaic_fileobj, "contacts") ) then
          ncontacts = get_mosaic_ncontacts(ocean_mosaic_fileobj)
          if(ncontacts < 1) call mpp_error(FATAL,'==>Error from ice_grid_mod(set_ice_grid): '//&
               'number of contacts should be larger than 0 when field contacts exist in file '//trim(ocean_mosaic) )
          if(ncontacts > 2) call mpp_error(FATAL,'==>Error from ice_grid_mod(set_ice_grid): '//&
               'number of contacts should be no larger than 2')
          call get_mosaic_contact( ocean_mosaic_fileobj, tile1(1:ncontacts), tile2(1:ncontacts),           &
               istart1(1:ncontacts), iend1(1:ncontacts), jstart1(1:ncontacts), jend1(1:ncontacts), &
               istart2(1:ncontacts), iend2(1:ncontacts), jstart2(1:ncontacts), jend2(1:ncontacts)  )
          do m = 1, ncontacts
             if(istart1(m) == iend1(m) ) then  ! x-direction contact, only cyclic condition
                if(istart2(m) .NE. iend2(m) ) call mpp_error(FATAL,  &
                     "==>Error from ice_grid_mod(set_ice_grid): only cyclic condition is allowed for x-boundary")
                x_cyclic = .true.
             else if( jstart1(m) == jend1(m) ) then  ! y-direction contact, cyclic or folded-north
                if( jstart1(m) == jstart2(m) ) then ! folded north
                   tripolar_grid=.true.
                else 
                   call mpp_error(FATAL, "==>Error from ice_grid_mod(set_ice_grid): "//&
                     "only folded-north condition is allowed for y-boundary")
                end if
             else 
                call mpp_error(FATAL,  &
                     "==>Error from ice_grid_mod(set_ice_grid): invalid boundary contact")
             end if
          end do
       end if
       !--- get grid size
       call get_variable_size(ocean_hgrid_fileobj, 'x', dims(1:2))
       if(mod(dims(1),2) .NE. 1) call mpp_error(FATAL, '==>Error from ice_grid_mod(set_ice_grid): '//&
            'x-size of x in file '//trim(ocean_hgrid)//' should be 2*ni+1')
       if(mod(dims(2),2) .NE. 1) call mpp_error(FATAL, '==>Error from ice_grid_mod(set_ice_grid): '//&
            'y-size of x in file '//trim(ocean_hgrid)//' should be 2*nj+1')
       im = dims(1)/2 
       jm = dims(2)/2 
  end if

    !< Close the files
    if(grid_version == VERSION_2) then
       if(coupler_mosaic) then
          call close_file(ocean_mosaic_fileobj)
          deallocate(ocean_mosaic_fileobj)
       else !< Here ocean_mosaic is the same as the grid_file
          nullify(ocean_mosaic_fileobj)
       endif
       call close_file(ocean_hgrid_fileobj)
       deallocate(ocean_hgrid_fileobj)
    else !< Here ocean_hgrid is the same as the grid_file
       nullify(ocean_hgrid_fileobj)
    endif
    call close_file(grid_fileobj)
    if(x_cyclic) then
       call mpp_error(NOTE, "==>Note from ice_grid_mod: x_boundary_type is cyclic")
    else
       call mpp_error(NOTE, "==>Note from ice_grid_mod: x_boundary_type is solid_walls")
    end if
   if(tripolar_grid) then
       call mpp_error(NOTE, "==>Note from ice_grid_mod: y_boundary_type is fold_north_edge")
    else
       call mpp_error(NOTE, "==>Note from ice_grid_mod: y_boundary_type is solid_walls")
    end if

  if (PRESENT(grid_name)) then
     name = grid_name
  else
     name = 'ocean'
  endif

  ni = grid_ni
  nj = grid_nj
  
end subroutine set_ocean_grid_size
! </SUBROUTINE> NAME="set_ocean_grid_size"
!
!Following are the available fields in mosaic files
!--------------------------------------------------------
!Mosaic file     fields
!--------------------------------------------------------
!ocean_hgrid.nc  x, y, dx, dy, angle_dx, area
!ocean_vgrid.nc  zeta
!topog.nc        depth
!
! </DESCRIPTION>
subroutine set_ocean_hgrid_arrays(geolon,geolat,wet,domain)

  real, dimension(:,:), intent(inout) :: geolon, geolat,wet
  type(domain2D),       intent(in)    :: domain

  real, dimension(:),   allocatable          :: data
  real, dimension(:,:), allocatable          :: tmp
  real, dimension(:,:), allocatable          :: tmp_local
  real, dimension(:,:), allocatable          :: tmp1_local
  real, dimension(:,:), allocatable          :: tmp2_local
  real, dimension(:,:), allocatable          :: depth
  real, dimension(:,:), allocatable          :: tmpx
  real, dimension(:,:), allocatable          :: tmpy
  
  integer :: i, j, k, lon_Tripol, ni, nj
  integer :: ioff, joff, iend, jend
  character(len=128) :: grd_file ! contains wet field
  character(len=128) :: topog_file
  type(FmsNetcdfDomainFile_t)         :: ocean_hgrid_fileobj_domain
  type(FmsNetcdfDomainFile_t)         :: ocean_topog_fileobj
  type(domain2D)    :: domain2
  integer :: isc, iec, jsc, jec
  integer :: is, ie, js, je
  character(len=20)                   :: dim_names(2) !> Array of dimension names
  ! set the grid points coordinates (degrees) and grid spacing (degrees)


  grd_file='INPUT/grid_spec.nc'
  topog_file='INPUT/topog.nc'
  ni = grid_ni;nj = grid_nj

  if (size(geolon,1).ne.ni+1) call mpp_error(FATAL,'array size mismatch in call to set_ocean_hgrid_arrays')
  if (size(geolon,2).ne.nj+1) call mpp_error(FATAL,'array size mismatch in call to set_ocean_hgrid_arrays')
  if (size(geolat,1).ne.ni+1) call mpp_error(FATAL,'array size mismatch in call to set_ocean_hgrid_arrays')
  if (size(geolat,2).ne.nj+1) call mpp_error(FATAL,'array size mismatch in call to set_ocean_hgrid_arrays')

  !--- initialize grid data
  call mpp_get_compute_domain( domain, isc, iec, jsc, jec )
  call mpp_copy_domain(domain, domain2)
  call mpp_create_super_grid_domain(domain2)
  call mpp_get_compute_domain(domain2, is, ie, js, je)
  call mpp_define_io_domain(domain2, (/1,1/))
  if(is .NE. 2*isc-1 .OR. ie .NE. 2*iec+1 .OR. js .NE. 2*jsc-1 .OR. je .NE. 2*jec+1) then
    call mpp_error(FATAL, 'ice_grid_mod: supergrid domain is not set properly')
  endif
  allocate(tmpx(is:ie, js:je), tmpy(is:ie, js:je) )
  !< Open the ocean_hgrid file with the supegrid
  if ( .not. open_file(ocean_hgrid_fileobj_domain, ocean_hgrid, "read", Domain2)) then
    call mpp_error(FATAL, 'set_ice_grid: error opening '//trim(ocean_hgrid))
  endif
  call get_variable_dimension_names(ocean_hgrid_fileobj_domain, "x", dim_names)
  call register_axis(ocean_hgrid_fileobj_domain, dim_names(1), "x")
  call register_axis(ocean_hgrid_fileobj_domain, dim_names(2), "y")
  call register_field(ocean_hgrid_fileobj_domain, "x", "double", dim_names)
  call register_field(ocean_hgrid_fileobj_domain, "y", "double", dim_names)
  call read_data(ocean_hgrid_fileobj_domain, 'x', tmpx)
  call read_data(ocean_hgrid_fileobj_domain, 'y', tmpy)
  call close_file(ocean_hgrid_fileobj_domain)

  !Example:
  !print*,'ni,nj',ni,nj                       ! 1440        1161
  !                                           ncores=2, layout=2,1
  !print*,'is,ie,js,je',is,ie,js,je           !core1    1        1441           1        2323
  !print*,'is,ie,js,je',is,ie,js,je           !core2 1441        2881           1        2323
  !print*,'isc,iec,jsc,jec',isc,iec,jsc,jec   !core1    1         720           1        1161
  !print*,'isc,iec,jsc,jec',isc,iec,jsc,jec   !core2  721        1440           1        1161
  ! is=2*isc-1, ie=2*iec+1
  ! js=2*jsc-1, je=2*jec+1
  !
  !We want to create the global lon and lat from grid data
  !On each core, pick every other tmpx (or tmpy) in tmp
  geolon(isc:iec+1,jsc:jec+1) = tmpx(is:ie:2,js:je:2)
  geolat(isc:iec+1,jsc:jec+1) = tmpy(is:ie:2,js:je:2)

  !--- wet / depth
  allocate(depth(isc:iec,jsc:jec))
  if ( .not. open_file(ocean_topog_fileobj, topog_file, "read", Domain)) then
     call mpp_error(FATAL, 'set_ice_grid: error opening '//trim(topog_file))
  endif
  call get_variable_dimension_names(ocean_topog_fileobj, "depth", dim_names)
  call register_axis(ocean_topog_fileobj, dim_names(1), "x")
  call register_axis(ocean_topog_fileobj, dim_names(2), "y")
  call register_field(ocean_topog_fileobj, "depth", "double", dim_names)
  call read_data(ocean_topog_fileobj, 'depth', depth(isc:iec,jsc:jec))
  call close_file(ocean_topog_fileobj)
  where ( depth > 0.0 )
    wet = 1.0
  elsewhere
    wet = 0.0
  end where

  !Global arrays that do not work for multi pe ocean and should not be used
  !allocate(tmp(ni+1,nj+1))
  !--- xc
  !tmp(1:ni+1,1:nj+1) = tmpx(1:2*ni+1:2,1:2*nj+1:2)
  !x_c = tmp
  !--- yc
  !tmp(1:ni+1,1:nj+1) = tmpy(1:2*ni+1:2,1:2*nj+1:2)
  !y_c = tmp

  !where ( depth > 0.0 )
  !  grid_wet = 1.0
  !elsewhere
  !  grid_wet = 0.0
  !end where
  !geolon=x_c; geolat=y_c; wet=grid_wet

end subroutine set_ocean_hgrid_arrays

end module ocean_grids_mod
