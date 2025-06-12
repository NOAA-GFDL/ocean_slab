module ocean_atm_chemical_fluxes_iob

  !This modules provides provides an interface to set the ice/ocean boundaries (iob) used by the coupler to exchange tracers between ocean and atmosphere
  !Currently, only DMS and NH3 are implemented


  use time_manager_mod,       only : time_type
  use diag_manager_mod,       only : diag_axis_init, register_diag_field, send_data
  use atmos_ocean_fluxes_mod, only : aof_set_coupler_flux
  use coupler_types_mod,      only : coupler_2d_bc_type,coupler_1d_bc_type
  use coupler_types_mod,      only : ind_flux, ind_deltap, ind_kw
  use coupler_types_mod,      only : ind_alpha,ind_csurf,ind_sc_no
  use data_override_mod,      only : data_override
  use constants_mod,          only : WTMN, WTMAIR,rdgas
  use ocean_atm_chemical_fluxes_utils, only : vb_nh3, vb_dms
  use ocean_atm_chemical_fluxes_utils, only : get_nh3_ocean_atm_flux_property, get_dms_ocean_atm_flux_property
  use ocean_atm_chemical_fluxes_utils, only : schmidt_w_dms, schmidt_w_nh3  
  
  
  implicit none ; private

  public ocean_atm_chemical_fluxes_iob_init
  public ocean_atm_chemical_fluxes_iob_set
  
  character(len=10), parameter :: module_name = 'ocean_flux'  

  integer :: id_nh3_sc_no=-1, id_nh3_csurf=-1, id_nh3_alpha=-1, id_nh3_kw=-1
  integer :: id_dms_sc_no=-1, id_dms_csurf=-1, id_dms_alpha=-1, id_dms_kw=-1
  integer :: id_phos=-1, id_sos=-1, id_pka_nh3=-1, id_nh4_csurf=-1, id_tos=-1

  integer :: ind_nh3_flux = 0
  integer :: ind_dms_flux = 0

  real, parameter :: WTMDMS = 62.136
    
contains

  subroutine ocean_atm_chemical_fluxes_iob_init(ocean_time, axt, is,ie,js,je, do_nh3, do_dms)
    type(time_type),          intent(in) :: ocean_time
    integer, dimension(2),    intent(in) :: axt
    integer,                  intent(in) :: is, ie, js, je
    logical,                  intent(in) :: do_nh3, do_dms


    if(do_nh3) call ocean_atm_chemical_fluxes_init_nh3(ocean_time, axt, is,ie,js,je)
    if(do_dms) call ocean_atm_chemical_fluxes_init_dms(ocean_time, axt, is,ie,js,je)

    !Register diagnostics
    id_nh4_csurf = register_diag_field(module_name, 'nh4_csurf',axt, ocean_time, 'NH4 surface concentration',  &
                                       'mol/m^3', missing_value=1.e10)
    id_phos      = register_diag_field(module_name, 'phos',axt, ocean_time, 'ocean surface pH', &
                                       'unitless', missing_value=1.e10)
    id_sos       = register_diag_field(module_name, 'sos',axt, ocean_time, 'ocean surface salt', &
                                       'psu', missing_value=1.e10)
    id_tos       = register_diag_field(module_name, 'tos',axt, ocean_time, 'ocean surface temperature', &
                                       'C', missing_value=1.e10)

  end subroutine ocean_atm_chemical_fluxes_iob_init

  subroutine ocean_atm_chemical_fluxes_init_nh3(ocean_time, axt, is,ie,js,je)
    type(time_type),          intent(in) :: ocean_time
    integer, dimension(2),    intent(in) :: axt
    integer,                  intent(in) :: is, ie, js, je

    !set ocean/atm fluxes for nh3
    ind_nh3_flux = aof_set_coupler_flux('nh3_flux',      &
         flux_type         = 'air_sea_gas_flux_generic', &
         implementation    = 'johnson',                  &
         mol_wt            = WTMN,                       &
         param             = (/ 17., vb_nh3 /),             &
         ice_restart_file  = 'ice_generic_coupler_fluxes.res.nc',   &
         ocean_restart_file= 'ocean_generic_coupler_fluxes.res.nc'  &
         )
    
    !Register diagnostics
    id_nh3_sc_no = register_diag_field(module_name, 'nh3_sc_no',axt, ocean_time, 'NH3 Schmidt Number',  &
                                       'unitless', missing_value=1.e10)
    id_nh3_csurf = register_diag_field(module_name, 'nh3_csurf',axt, ocean_time, 'NH3 surface concentration',  &
                                       'mol/m^3', missing_value=1.e10)
    id_pka_nh3   = register_diag_field(module_name, 'pka_nh3',axt, ocean_time, 'pka of NH3',&
                                     'unitless', missing_value=1.e10)
    id_nh3_alpha = register_diag_field(module_name, 'nh3_alpha',axt, ocean_time, 'NH3 solubilty',  &
                                       'mol/m3/atm', missing_value=1.e10)
    id_nh3_kw    = register_diag_field(module_name, 'nh3_kw',axt, ocean_time, 'NH3 Gas Exchange piston velocity',&
                                    'm/sec', missing_value=1.e10)

  end subroutine ocean_atm_chemical_fluxes_init_nh3

  subroutine ocean_atm_chemical_fluxes_init_dms(ocean_time, axt, is,ie,js,je)
    type(time_type),          intent(in) :: ocean_time
    integer, dimension(2),    intent(in) :: axt
    integer,                  intent(in) :: is, ie, js, je

    !set ocean/atm fluxes for dms
    ind_dms_flux = aof_set_coupler_flux('dms_flux',      &
         flux_type         = 'air_sea_gas_flux_generic', &
         implementation    = 'johnson',                  &
         mol_wt            = WTMDMS,                       &
         param             = (/ WTMDMS*1e3, vb_dms /),             &
         ice_restart_file  = 'ice_generic_coupler_fluxes.res.nc',   &
         ocean_restart_file= 'ocean_generic_coupler_fluxes.res.nc'  &
         )
    !Register diagnostics
    id_dms_sc_no = register_diag_field(module_name, 'dms_sc_no',axt, ocean_time, 'DMS Schmidt Number',  &
                                       'unitless', missing_value=1.e10)
    id_dms_csurf = register_diag_field(module_name, 'dms_csurf',axt, ocean_time, 'DMS surface concentration',  &
                                       'mol/m^3', missing_value=1.e10)
    id_dms_alpha = register_diag_field(module_name, 'dms_alpha',axt, ocean_time, 'DMS solubilty',  &
                                       'mol/m3/atm', missing_value=1.e10)
    id_dms_kw    = register_diag_field(module_name, 'dms_kw',axt, ocean_time, 'DMS Gas Exchange piston velocity',&
                                    'm/sec', missing_value=1.e10)

  end subroutine ocean_atm_chemical_fluxes_init_dms

  subroutine ocean_atm_chemical_fluxes_iob_set(ocean_time, is, ie, js, je, ocean_sst, ocean_mask,&
                                      do_nh3, do_dms, dms_surf,nh4_surf,ph_surf,salt_surf,&
                                      ocean_sfc_fields,iob_fluxes)
    
    type(time_type),          intent(in)    :: ocean_time
    integer,                  intent(in)    :: is, ie, js, je
    real, dimension(is:,js:), intent(in)    :: ocean_sst
    logical, dimension(is:,js:), intent(in) :: ocean_mask
    logical,                  intent(in)    :: do_nh3, do_dms   !< is there nh3 and/or dms exchange
    real, dimension(is:,js:), intent(in)    :: dms_surf,nh4_surf,ph_surf,salt_surf !< surface concentrations
    type(coupler_2d_bc_type), intent(inout) :: ocean_sfc_fields !< ocean_public_type%fields
    type(coupler_2d_bc_type), intent(in)    :: iob_fluxes       !< ice_ocean_boundary_type%fluxes

    logical                                 :: sent    

    if(do_nh3) call ocean_atm_chemical_fluxes_set_iob_nh3(ocean_time, is, ie, js, je, ocean_sst, ocean_mask,&
                                                        nh4_surf,ph_surf,salt_surf,&
                                                        ocean_sfc_fields,iob_fluxes)
    if(do_dms) call ocean_atm_chemical_fluxes_set_iob_dms(ocean_time, is, ie, js, je, ocean_sst, ocean_mask,&
                                                        dms_surf,ph_surf,salt_surf,&
                                                        ocean_sfc_fields,iob_fluxes)

    if (id_sos>0)  sent = send_data(id_sos,  salt_surf, ocean_time, mask=ocean_mask)
    if (id_tos>0)  sent = send_data(id_tos,  ocean_sst, ocean_time, mask=ocean_mask)
    if (id_phos>0) sent = send_data(id_phos, ph_surf,   ocean_time, mask=ocean_mask)
        
  end subroutine ocean_atm_chemical_fluxes_iob_set

  subroutine ocean_atm_chemical_fluxes_set_iob_nh3(ocean_time, is, ie, js, je, sstc, ocean_mask,&
                                                 nh4_surf,pH_surf,salt_surf,&
                                                 ocean_sfc_fields,iob_fluxes)
    
    type(time_type),          intent(in)    :: ocean_time
    integer,                  intent(in)    :: is, ie, js, je
    real, dimension(is:,js:), intent(in)    :: sstc
    logical, dimension(is:,js:), intent(in) :: ocean_mask
    real, dimension(is:,js:), intent(in)    :: nh4_surf,ph_surf,salt_surf
    type(coupler_2d_bc_type), intent(inout) :: ocean_sfc_fields
    type(coupler_2d_bc_type), intent(in)    :: iob_fluxes

    logical :: sent
    real            :: ltr,tr
    integer         :: i,j

    real, dimension(is:ie,js:je) :: nh3_alpha,nh3_csurf,nh3_sc_no,pka_nh3,nh3_kw

    nh3_kw(:,:) = iob_fluxes%bc(ind_nh3_flux)%field(ind_kw)%values(is:ie,js:je)

    do i = is,ie; do j=js,je
      if(ocean_mask(i,j)) then
       call get_nh3_ocean_atm_flux_property(sstc(i,j), salt_surf(i,j), nh4_surf(i,j), pH_surf(i,j), 1., &
                                            nh3_alpha(i,j), nh3_csurf(i,j), pKa_nh3 = pKa_nh3(i,j))
         
       ! pka_nh3(i,j)   = calc_pka_nh3(sstc,salt_surf(i,j))
       ! tr             = 298.15/(sstc+273.15)-1.
       ! ltr            = -tr+log(298.15/(sstc+273.15))
       ! !calculate solubility/schmidt number for NH3
       ! nh3_alpha(i,j) = 5.76e1*exp(13.79*tr-5.39*ltr)*997.

       ! nh3_alpha(i,j) = nh3_alpha(i,j)&
       !     /saltout_correction(101325./(1.e-3*rdgas*wtmair*(sstc+273.15)*nh3_alpha(i,j)),vb_nh3,salt_surf(i,j)) !mol/m3/atm
       ! nh3_csurf(i,j) = nh4_surf(i,j)/(1.+10**(pka_nh3(i,j)-max(min(ph_surf(i,j),11.),3.))) !in mol/m3
       nh3_sc_no(i,j) = schmidt_w_nh3(sstc(i,j),salt_surf(i,j))
      endif
    enddo;enddo

    ocean_sfc_fields%bc(ind_nh3_flux)%field(ind_sc_no)%values(is:ie,js:je) = nh3_sc_no
    ocean_sfc_fields%bc(ind_nh3_flux)%field(ind_csurf)%values(is:ie,js:je) = nh3_csurf
    ocean_sfc_fields%bc(ind_nh3_flux)%field(ind_alpha)%values(is:ie,js:je) = nh3_alpha

    if (id_nh3_sc_no>0) sent = send_data(id_nh3_sc_no, nh3_sc_no, ocean_time, mask=ocean_mask)
    if (id_nh3_csurf>0) sent = send_data(id_nh3_csurf, nh3_csurf, ocean_time, mask=ocean_mask)
    if (id_nh4_csurf>0) sent = send_data(id_nh4_csurf, nh4_surf, ocean_time, mask=ocean_mask)
    if (id_nh3_alpha>0) sent = send_data(id_nh3_alpha, nh3_alpha, ocean_time, mask=ocean_mask)
    if (id_pka_nh3>0)   sent = send_data(id_pka_nh3,   pka_nh3, ocean_time, mask=ocean_mask)
    if (id_nh3_kw>0) sent = send_data(id_nh3_kw, nh3_kw, ocean_time, mask=ocean_mask)

  end subroutine ocean_atm_chemical_fluxes_set_iob_nh3

  subroutine ocean_atm_chemical_fluxes_set_iob_dms(ocean_time, is, ie, js, je, sstc, ocean_mask,&
       dms_surf,ph_surf,salt_surf,&
       ocean_sfc_fields,iob_fluxes)
    type(time_type),          intent(in)    :: ocean_time
    integer,                  intent(in)    :: is, ie, js, je
    real, dimension(is:,js:), intent(in)    :: sstc
    logical, dimension(is:,js:), intent(in) :: ocean_mask
    real, dimension(is:,js:), intent(in)    :: dms_surf,ph_surf,salt_surf
    type(coupler_2d_bc_type), intent(inout) :: ocean_sfc_fields
    type(coupler_2d_bc_type), intent(in)    :: iob_fluxes

    logical :: sent
    integer         :: i,j
    real, dimension(size(ocean_mask,1),size(ocean_mask,2)) :: dms_alpha,dms_sc_no,dms_kw, dms_csurf

    dms_kw(is:ie,js:je) = iob_fluxes%bc(ind_dms_flux)%field(ind_kw)%values(is:ie,js:je)
    if (id_dms_kw>0) sent = send_data(id_dms_kw, dms_kw, ocean_time, mask=ocean_mask)

    do i = is,ie; do j=js,je
      if(ocean_mask(i,j)) then
         call get_dms_ocean_atm_flux_property(sstc(i,j),salt_surf(i,j),dms_surf(i,j),pH_surf(i,j),1., &
              dms_alpha(i,j), dms_csurf(i,j))
         dms_sc_no(i,j) = schmidt_w_dms(sstc(i,j))
      endif
    enddo;enddo

    ocean_sfc_fields%bc(ind_dms_flux)%field(ind_sc_no)%values(is:ie,js:je) = dms_sc_no
    ocean_sfc_fields%bc(ind_dms_flux)%field(ind_csurf)%values(is:ie,js:je) = dms_csurf
    ocean_sfc_fields%bc(ind_dms_flux)%field(ind_alpha)%values(is:ie,js:je) = dms_alpha

    if (id_dms_sc_no>0) sent = send_data(id_dms_sc_no, dms_sc_no, ocean_time, mask=ocean_mask)
    if (id_dms_csurf>0) sent = send_data(id_dms_csurf, dms_csurf, ocean_time, mask=ocean_mask)
    if (id_dms_alpha>0) sent = send_data(id_dms_alpha, dms_alpha, ocean_time, mask=ocean_mask)

  end subroutine ocean_atm_chemical_fluxes_set_iob_dms

end module ocean_atm_chemical_fluxes_iob
