module ocean_model_mod

  use    constants_mod, only:  Tfreeze, hlv, hlf, pi

  use time_manager_mod, only: time_type, operator(+), operator(>), get_date, &
                              get_time, set_time

  use mpp_mod,         only: mpp_pe, mpp_npes

  use mpp_domains_mod, only: mpp_domains_init, mpp_define_domains, domain2D, &
                             mpp_define_layout, mpp_get_compute_domain,      &
                             mpp_get_layout, FOLD_NORTH_EDGE, CYCLIC_GLOBAL_DOMAIN

  use fms_mod, only: open_namelist_file, close_file, check_nml_error, error_mesg, &
                     FATAL, write_version_number, stdlog, open_restart_file,      &
                     file_exist, read_data, write_data, set_domain, mpp_pe,       &
                     mpp_root_pe, open_restart_file

  use diag_manager_mod, only: diag_axis_init, register_diag_field, send_data

  use ice_spec_mod,     only: get_sea_surface

  implicit none
  include 'netcdf.inc'
  private

!-----------------------------------------------------------------------
!----------------- public interfaces -----------------------------------

  public :: ocean_model_init, ocean_model_end, update_ocean_model, ocean_data_type, &
            read_ice_ocean_boundary, write_ice_ocean_boundary,                      &
            init_default_ice_ocean_boundary

!-----------------------------------------------------------------------
character(len=128), parameter :: version = '$Id: ocean_model.F90,v 1.4 2003/04/09 21:11:32 fms Exp $'
character(len=128), parameter :: tagname = '$Name: inchon $'

  type ocean_data_type
     type(domain2D) :: Domain

     real, pointer, dimension(:,:) :: t_surf, s_surf, sea_lev, &
          frazil, u_surf, v_surf

     logical, pointer, dimension(:,:) :: mask
     type (time_type)                 :: Time, Time_step
     integer, pointer :: pelist(:)
     logical :: pe
  end type ocean_data_type
!Balaji
  type, public :: ice_ocean_boundary_type
     real, dimension(:,:), pointer :: u_flux, v_flux, t_flux, q_flux, salt_flux, lw_flux, sw_flux, lprec, fprec
     real, dimension(:,:), pointer :: runoff, calving
     real, dimension(:,:), pointer :: p
     real, dimension(:,:,:), pointer :: data !collective field for "named" fields above
     integer :: xtype             !REGRID, REDIST or DIRECT
  end type ice_ocean_boundary_type


  real, allocatable, dimension (:,:) :: geo_lonv, geo_latv, geo_lon, geo_lat

  real, allocatable, dimension (:,:  ) :: dum1
  real, allocatable, dimension (:,:,:) :: dum2

  integer :: im, jm
  real, allocatable, dimension(:) :: xb1d, yb1d ! 1d global grid for diag_manager

  integer :: id_sst, id_hflx, id_swflx, id_lwflx, id_shflx, id_lhflx, &
       id_snwflx, id_frazil

  logical :: sent
  real    :: mlcp
!
! namelist
!
  real    :: mixed_layer_depth = 40.
  real    :: mixed_layer_salin = 33.333
  integer :: layout(2)=(/0,0/)

  namelist /ocean_model_nml/ mixed_layer_depth, mixed_layer_salin, layout

!-----------------------------------------------------------------------
!-------- mpp domain2d types ---------

contains

  subroutine ocean_model_init (Ocean, Time_init, Time, Time_step)

    type (ocean_data_type), intent(inout) :: Ocean
    type (time_type), intent(in) :: Time_init, Time, Time_step

    real, allocatable, dimension(:,:) :: rmask
    integer :: unit, ierr, io
    integer :: i, j, is, ie, js, je, domain_flags
    integer :: rcode, ncid, varid, dims(4), start(4), nread(4)
    character(len=80) :: domainname

    Ocean%Time      = Time
    Ocean%Time_step = Time_step
!
! read namelist
!
    unit = open_namelist_file()
    ierr=1
    do while (ierr /= 0)
      read(unit, nml=ocean_model_nml, iostat=io, end=10)
      ierr = check_nml_error (io, 'ocean_model_nml')
    enddo
10  call close_file (unit)
!
! write version number and namelist
!
    call write_version_number(version, tagname)
    if ( mpp_pe() == mpp_root_pe() ) write (stdlog(), nml=ocean_model_nml)

    rcode = nf_open('INPUT/grid_spec.nc',0,ncid)
    if (rcode/=0) call error_mesg ('ocean_model_mod', &
         'cannot open INPUT/grid_spec.nc', FATAL)
    rcode = nf_inq_varid(ncid, 'wet', varid)
    if (rcode/=0) call error_mesg ('ocean_model_mod', &
         'cannot find wet on INPUT/grid_spec.nc', FATAL)
    rcode = nf_inq_vardimid(ncid, varid, dims)
    rcode = nf_inq_dimlen(ncid, dims(1), im)
    rcode = nf_inq_dimlen(ncid, dims(2), jm)
!
! set up domains
!
    call mpp_domains_init
    if( layout(1).EQ.0 .AND. layout(2).EQ.0 )call mpp_define_layout( (/1,im,1,jm/), mpp_npes(), layout )
    if( layout(1).NE.0 .AND. layout(2).EQ.0 )layout(2) = mpp_npes()/layout(1)
    if( layout(1).EQ.0 .AND. layout(2).NE.0 )layout(1) = mpp_npes()/layout(2)
    domainname = 'ML Ocean'
    call mpp_define_domains( (/1,im,1,jm/), layout, Ocean%Domain, xflags=CYCLIC_GLOBAL_DOMAIN, &
         name=domainname, yflags=FOLD_NORTH_EDGE )
!         yflags=CYCLIC_GLOBAL_DOMAIN )
    call mpp_get_compute_domain( Ocean%Domain, is, ie, js, je )

    allocate ( rmask (is:ie, js:je), Ocean % mask (is:ie, js:je) )
    allocate ( geo_lon  (is:ie  , js:je  ), geo_lat  (is:ie  , js:je  ) )

    start = 1; nread = 1;
    start(1) = is; nread(1) = ie-is+1;
    start(2) = js; nread(2) = je-js+1;
    rcode = nf_get_vara_double(ncid, varid, start, nread, rmask)
    Ocean % mask = .false.; where (rmask > 0.5) Ocean % mask = .true.
    deallocate ( rmask )

    allocate ( geo_lonv (1:im+1,1:jm+1), geo_latv (1:im+1,1:jm+1) )
    start = 1; nread = 1;
    nread(1) = im+1;
    nread(2) = jm+1;
    rcode = nf_inq_varid(ncid, 'geo_lonc', varid)
    if (rcode/=0) call error_mesg ('ocean_model_mod', &
         'cannot find geo_lonc on INPUT/grid_spec.nc', FATAL)
    rcode = nf_get_vara_double(ncid, varid, start, nread, geo_lonv)
    rcode = nf_inq_varid(ncid, 'geo_latc', varid)
    if (rcode/=0) call error_mesg ('ocean_model_mod', &
         'cannot find geo_latc on INPUT/grid_spec.nc', FATAL)
    rcode = nf_get_vara_double(ncid, varid, start, nread, geo_latv)

    geo_lon = (geo_lonv(is:ie,js:je)    +geo_lonv(is+1:ie+1,js:je) &             
         +geo_lonv(is:ie,js+1:je+1)+geo_lonv(is+1:ie+1,js+1:je+1))/4
    geo_lat = (geo_latv(is:ie,js:je)    +geo_latv(is+1:ie+1,js:je) &
         +geo_latv(is:ie,js+1:je+1)+geo_latv(is+1:ie+1,js+1:je+1))/4

    allocate ( xb1d (im+1) )
    allocate ( yb1d (jm+1) )
    xb1d = sum(geo_lonv,2)/(jm+1);
    yb1d = sum(geo_latv,1)/(im+1);

    deallocate (geo_lonv)
    deallocate (geo_latv)

    mlcp = mixed_layer_depth*4e6

    allocate( Ocean%t_surf (is:ie,js:je), &
              Ocean%s_surf (is:ie,js:je), &
              Ocean%u_surf (is:ie,js:je), &
              Ocean%v_surf (is:ie,js:je), &
              Ocean%sea_lev(is:ie,js:je), &
              Ocean%frazil (is:ie,js:je)  )

    Ocean%sea_lev = 0.
    Ocean%s_surf  = mixed_layer_salin;

    allocate ( dum1(is:ie,js:je), dum2(is:ie,js:je,2) )

!  The call to get_sea_surface is commented out because get_sea_surface
!  is also called in the sis ice model and it cannot put the fields on
!  the correct domain decomposition for both the ocean and ice models
!  at the same time. This is because get_sea_surface calls data_override,
!  which puts each override field on only one model domain, which is
!  specified in the data_table.
!  
!  A getaround is to initialize ssts to a simple function of latitude.

!   call get_sea_surface(Ocean%Time, Ocean%t_surf, dum2, dum1)

    if ( file_exist('INPUT/ocean_model.res')) then

!         ---- set domain for global i/o ----
        call set_domain ( Ocean%Domain )

        unit = open_restart_file ('INPUT/ocean_model.res','read')

        call read_data ( unit, Ocean%t_surf )
        call read_data ( unit, Ocean%u_surf )
        call read_data ( unit, Ocean%v_surf )
        call read_data ( unit, Ocean%frazil )
        call close_file (unit)
    else
!     Cold start ssts are 0C poleward of 65 deg lat and 28C at equator
        Ocean%t_surf = 34*cos(pi*geo_lat/180.)**2 - 6. + Tfreeze
        where (Ocean%t_surf < Tfreeze) Ocean%t_surf = Tfreeze
        Ocean%u_surf  = 0.
        Ocean%v_surf  = 0.
        Ocean%frazil  = 0.
    endif

    call ocean_diagnostics (Ocean, Ocean%Time)

  end subroutine ocean_model_init

  subroutine update_ocean_model( Ice_boundary, Ocean, &
       ocean_seg_start, ocean_seg_end, num_ocean_calls )

    type(ice_ocean_boundary_type), intent(in) :: Ice_boundary
    type (ocean_data_type), intent(inout) :: Ocean
    logical, intent(in), optional :: ocean_seg_start, ocean_seg_end
    integer ,intent(in), optional :: num_ocean_calls


    real, dimension(size(Ocean%mask,1),size(Ocean%mask,2)) :: sst, hflx
    real    :: dt_ocean
    integer :: dy, sc

!check if required boundary fields have been initialized
    if( .NOT.ASSOCIATED(Ice_boundary%sw_flux) .OR. &
        .NOT.ASSOCIATED(Ice_boundary%lw_flux) .OR. &
        .NOT.ASSOCIATED(Ice_boundary%fprec)   .OR. &
        .NOT.ASSOCIATED(Ice_boundary%calving) .OR. &
        .NOT.ASSOCIATED(Ice_boundary%t_flux)  .OR. &
        .NOT.ASSOCIATED(Ice_boundary%q_flux) ) &
         call error_mesg( 'Update_ocean_model', 'Ice_ocean_boundary not correctly initialized.', FATAL )
    Ocean%Time = Ocean%Time + Ocean%Time_step

    call get_time(Ocean%Time_step,sc,dy)
    dt_ocean = 86400*dy + sc
    hflx = 0.0
    mlcp = 4e6*mixed_layer_depth
    where (Ocean%mask)
        hflx = Ice_boundary%sw_flux + Ice_boundary%lw_flux - &
             (Ice_boundary%fprec+Ice_boundary%calving)*hlf - Ice_boundary%t_flux - Ice_boundary%q_flux*hlv
        Ocean%t_surf = Ocean%t_surf + dt_ocean*hflx/mlcp
    end where

    where (Ocean%mask .and. Ocean%t_surf < Tfreeze-0.054*mixed_layer_salin)
        Ocean%frazil = (Tfreeze-0.054*mixed_layer_salin-Ocean%t_surf)*mlcp
        Ocean%t_surf =  Tfreeze-0.054*mixed_layer_salin
    else where
        Ocean%frazil = 0.0
    end where

!-----------------------------------------------------------------------

    sst = 0.0; where (Ocean%mask) sst = Ocean%t_surf-Tfreeze

    if (id_sst    > 0) &
         sent = send_data(id_sst, sst, Ocean%Time, mask=Ocean%mask)
    if (id_hflx   > 0) &
         sent = send_data(id_hflx, hflx, Ocean%Time, mask=Ocean%mask)
    if (id_swflx  > 0) &
         sent = send_data(id_swflx, Ice_boundary%sw_flux, Ocean%Time, mask=Ocean%mask)
    if (id_lwflx  > 0) &
         sent = send_data(id_lwflx, Ice_boundary%lw_flux, Ocean%Time, mask=Ocean%mask)
    if (id_shflx  > 0) &
         sent = send_data(id_shflx, -Ice_boundary%t_flux, Ocean%Time, mask=Ocean%mask)
    if (id_lhflx  > 0) &
         sent = send_data(id_lhflx, -Ice_boundary%q_flux*hlv, Ocean%Time, mask=Ocean%mask)
    if (id_snwflx > 0) &
         sent = send_data(id_snwflx, -Ice_boundary%fprec*hlf, Ocean%Time, mask=Ocean%mask)
    if (id_frazil > 0) &
         sent = send_data(id_frazil, Ocean%frazil/dt_ocean, Ocean%Time, &
         mask=Ocean%mask)

  end subroutine update_ocean_model

  subroutine ocean_model_end (Ocean)

    type (ocean_data_type), intent(in) :: Ocean
    integer :: yr, mo, dy, hr, mn, sc

    integer :: unit

!    ---- set domain for global i/o ----
    call set_domain ( Ocean%Domain )

    unit = open_restart_file ('RESTART/ocean_model.res','write')

    call write_data ( unit, Ocean%t_surf )
    call write_data ( unit, Ocean%u_surf )
    call write_data ( unit, Ocean%v_surf )
    call write_data ( unit, Ocean%frazil )

    call close_file (unit)

  end subroutine ocean_model_end

  subroutine ocean_diagnostics (Ocean, Time)
    type (ocean_data_type), intent(in) :: Ocean
    type (time_type), intent(in) :: Time

    integer id_xt, id_yt

    id_xt = diag_axis_init('xto', (xb1d(1:im)+xb1d(2:im+1))/2, 'degrees_E', 'x', &
         set_name='ocean', Domain2=Ocean%Domain )
    id_yt = diag_axis_init('yto', (yb1d(1:jm)+yb1d(2:jm+1))/2, 'degrees_N', 'y', &
         set_name='ocean', Domain2=Ocean%Domain )

    id_sst = register_diag_field('ocean_model','SST',(/id_xt,id_yt/), Time, &
         'sea surface temp.',  'deg-C', missing_value=1.e10)

    id_hflx = register_diag_field('ocean_model','HFLX',(/id_xt,id_yt/),Time,&
         'surface heat flux',  'W/m^2', missing_value=1.e10)

    id_swflx = register_diag_field('ocean_model','SWFLX',(/id_xt,id_yt/), &
         Time, 'short wave flux', &
         'W/m^2', missing_value=1.e10)

    id_lwflx = register_diag_field('ocean_model','LWFLX',(/id_xt,id_yt/), &
         Time, 'long wave flux', 'W/m^2', &
         missing_value=1.e10)

    id_shflx = register_diag_field('ocean_model','SHFLX',(/id_xt,id_yt/), &
         Time, 'sensible heat flux', 'W/m^2', &
         missing_value=1.e10)

    id_lhflx = register_diag_field('ocean_model','LHFLX',(/id_xt,id_yt/), &
         Time, 'latent heat flux','W/m^2', &
         missing_value=1.e10)

    id_snwflx = register_diag_field('ocean_model','SNWFLX',(/id_xt,id_yt/), &
         Time,'latent heat of snow','W/m^2', &
         missing_value=1.e10)

    id_frazil = register_diag_field('ocean_model','FRAZIL'  ,(/id_xt,id_yt/), &
         Time, 'frazil', 'W/m^2', &
         missing_value=1.e10)
  end subroutine ocean_diagnostics

!#######################################################################
! This ocean_model doesn't support concurrent runs,
! so this routine should never be called. This is a dummy routine.
  subroutine read_ice_ocean_boundary(file_name,iob,Ocean)

    character(LEN=*),             intent(IN)    :: file_name  
    type(ice_ocean_boundary_type),intent(INOUT) :: iob
    type(ocean_data_type),        intent(IN)    :: Ocean

    call error_mesg('ocean_model_mod', 'ocean_mixed_layer model can not run concurrently', &
                    FATAL )
    return

  end subroutine read_ice_ocean_boundary

!#######################################################################
! This ocean_model doesn't support concurrent runs,
! so this routine should never be called. This is a dummy routine.
  subroutine write_ice_ocean_boundary(file_name,iob,Ocean)

    character(LEN=*),             intent(IN) :: file_name  
    type(ice_ocean_boundary_type),intent(IN) :: iob
    type(ocean_data_type),        intent(IN) :: Ocean

    call error_mesg('ocean_model_mod', 'ocean_mixed_layer model can not run concurrently', &
                    FATAL )
    return

  end subroutine write_ice_ocean_boundary

!#######################################################################
! dummy routine

  subroutine init_default_ice_ocean_boundary(iob)

    type(ice_ocean_boundary_type),intent(INOUT) :: iob

    return

  end subroutine init_default_ice_ocean_boundary

!#######################################################################

end module ocean_model_mod
