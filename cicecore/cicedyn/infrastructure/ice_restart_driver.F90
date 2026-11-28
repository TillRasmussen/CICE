!=======================================================================

! Read and write ice model restart files
!
! authors Elizabeth C. Hunke, LANL
!         William H. Lipscomb LANL
!         David Bailey, NCAR
!
! 2004-05: Block structure added by William Lipscomb
!          Restart module separated from history module
! 2006 ECH: Accepted some CESM code into mainstream CICE
!           Converted to free source form (F90)
! 2008 ECH: Rearranged order in which internal stresses are written and read
! 2010 ECH: Changed eice, esno to qice, qsno
! 2012 ECH: Added routines for reading/writing extended grid
! 2013 DAB: Added generic interfaces for writing restart fields.

      module ice_restart_driver

      use ice_kinds_mod
      use ice_arrays_column, only: oceanmixed_ice
      use ice_communicate, only: my_task, master_task
      use ice_constants, only: c0, c1, p5, &
          field_loc_center, field_loc_NEcorner, &
          field_loc_Eface, field_loc_Nface, &
          field_type_scalar, field_type_vector
      use ice_restart_shared, only: restart_dir, pointer_file, &
          runid, use_restart_time, lenstr, restart_coszen, restart_mod
      use ice_restart
      use ice_exit, only: abort_ice
      use ice_fileunits, only: nu_diag, nu_rst_pointer, nu_restart, nu_dump
      use ice_grid, only: tmask, opmask, grid_ice, grid_average_X2Y
      use icepack_intfc, only: icepack_warnings_flush, icepack_warnings_aborted
      use icepack_intfc, only: icepack_aggregate
      use icepack_intfc, only: icepack_query_tracer_indices, icepack_query_tracer_sizes
      use icepack_intfc, only: icepack_query_parameters
      use icepack_intfc, only: icepack_query_tracer_flags

      implicit none
      private
      public :: dumpfile, restartfile, restartfile_v4

      ! Scratch for write_restart_slot.  Every slot-backed field shares one
      ! dynMap, so the cells no slot writes are the same for all of them and
      ! only have to be zeroed once per dump, not once per field.
      real (kind=dbl_kind), dimension(:,:,:), allocatable, target :: wrk_slot
      ! same storage seen as (ij,iblk), so the unpack needs no block loop
      real (kind=dbl_kind), dimension(:,:), pointer :: wrk_flat => null()

!=======================================================================

      contains

!=======================================================================

!=======================================================================
!---! these subroutines write/read Fortran unformatted data files ..
!=======================================================================

! Dumps all values needed for a restart
! author Elizabeth C. Hunke, LANL

      subroutine dumpfile(filename_spec)

      use ice_blocks, only: nx_block, ny_block
      use ice_domain, only: nblocks
      use ice_domain_size, only: nilyr, nslyr, ncat, max_blocks
      use ice_dyn_shared, only: iceUmask, iceEmask, iceNmask, kdyn, &
          stressp_1_slot, stressp_2_slot, stressp_3_slot, stressp_4_slot, &
          stressm_1_slot, stressm_2_slot, stressm_3_slot, stressm_4_slot, &
          stress12_1_slot, stress12_2_slot, stress12_3_slot, stress12_4_slot, &
          stresspT_slot, stressmT_slot, stress12T_slot,                       &
          stresspU_slot, stressmU_slot, stress12U_slot
      use ice_flux, only: scale_factor, swvdr, swvdf, swidr, swidf, &
          strocnxT_iavg, strocnyT_iavg, sst, frzmlt
      use ice_flux, only: coszen
      use ice_grid, only: dynMap, unpack_from_slots
      use ice_dyn_shared, only: uvel_slot, vvel_slot, uvelE_slot, vvelE_slot, &
                                uvelN_slot, vvelN_slot
      ! The velocities are imported only as the no-dynamics fallback: with
      ! kdyn <= 0 the slot forms do not exist.  Otherwise dumpfile sources
      ! them from the slots and expands at the write.
      use ice_state, only: aicen, vicen, vsnon, trcrn, uvel, vvel, &
                           uvelE, vvelE, uvelN, vvelN
      use ice_state, only: aicen_slot, vicen_slot, vsnon_slot, trcrn_slot

      character(len=*), intent(in), optional :: filename_spec

      ! local variables

      integer (kind=int_kind) :: &
          i, j, k, iblk, &     ! counting indices
          nt_Tsfc, nt_sice, nt_qice, nt_qsno

      logical (kind=log_kind) :: diag

      real (kind=dbl_kind), dimension (nx_block,ny_block,max_blocks) :: &
         work1

      ! The velocity expanded out of the slots for the write.  The block
      ! arrays are no longer the restart's source: see expand_vel below.
      real (kind=dbl_kind), dimension (nx_block*ny_block,max_blocks) :: &
         workf

      ! The category state, likewise.  Heap, not stack: ncat times work1 is
      ! enough to matter at production block sizes.
      real (kind=dbl_kind), dimension (:,:,:,:), allocatable :: &
         workcat

      character (len=3) :: nchar

      character(len=*), parameter :: subname = '(dumpfile)'

      call icepack_query_tracer_indices(nt_Tsfc_out=nt_Tsfc, nt_sice_out=nt_sice, &
           nt_qice_out=nt_qice, nt_qsno_out=nt_qsno)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      if (present(filename_spec)) then
         call init_restart_write(filename_spec=filename_spec)
      else
         call init_restart_write
      endif

      diag = .true.

      !-----------------------------------------------------------------
      ! Zero out tracers over land
      !-----------------------------------------------------------------

      !$OMP PARALLEL DO PRIVATE(iblk,i,j)
      do iblk = 1, nblocks
         do j = 1, ny_block
         do i = 1, nx_block
            if (.not.tmask((j-1)*nx_block+i,iblk) .and. .not.opmask((j-1)*nx_block+i,iblk)) trcrn(i,j,:,:,iblk) = c0
         enddo
         enddo
      enddo
      !$OMP END PARALLEL DO

      !-----------------------------------------------------------------
      ! state variables
      ! Tsfc is the only tracer written to binary files.  All other
      ! tracers are written to their own dump/restart binary files.
      !-----------------------------------------------------------------

      allocate(workcat(nx_block,ny_block,ncat,max_blocks))

      call expand_cat(aicen_slot, aicen, workcat)
      call write_restart_field(nu_dump,0,workcat,'ruf8','aicen',ncat,diag)
      call expand_cat(vicen_slot, vicen, workcat)
      call write_restart_field(nu_dump,0,workcat,'ruf8','vicen',ncat,diag)
      call expand_cat(vsnon_slot, vsnon, workcat)
      call write_restart_field(nu_dump,0,workcat,'ruf8','vsnon',ncat,diag)
      call expand_trc(trcrn_slot, trcrn, nt_Tsfc, workcat)
      call write_restart_field(nu_dump,0,workcat,'ruf8','Tsfcn',ncat,diag)

      do k=1,nilyr
         write(nchar,'(i3.3)') k
         call expand_trc(trcrn_slot, trcrn, nt_sice+k-1, workcat)
         call write_restart_field(nu_dump,0,workcat,'ruf8', &
                                 'sice'//trim(nchar),ncat,diag)
      enddo

      do k=1,nilyr
         write(nchar,'(i3.3)') k
         call expand_trc(trcrn_slot, trcrn, nt_qice+k-1, workcat)
         call write_restart_field(nu_dump,0,workcat,'ruf8', &
                                 'qice'//trim(nchar),ncat,diag)
      enddo

      do k=1,nslyr
         write(nchar,'(i3.3)') k
         call expand_trc(trcrn_slot, trcrn, nt_qsno+k-1, workcat)
         call write_restart_field(nu_dump,0,workcat,'ruf8', &
                                 'qsno'//trim(nchar),ncat,diag)
      enddo

      deallocate(workcat)

      !-----------------------------------------------------------------
      ! velocity
      !-----------------------------------------------------------------
      ! ⚠ Sourced from the SLOTS, not from the block arrays.  The file keeps
      ! its two-dimensional shape -- that is the constraint -- but the array
      ! inside the model need not, so the expansion happens here, once per
      ! field, exactly as expand_a2D does for history.
      !
      ! Measured equal to the block form on gx3 (B, tripole), evpC and rmapC
      ! (C): zero cells differing in value AND zero differing only in the
      ! sign of zero.  The -0 words a restart does contain sit at cells that
      ! own a slot, so the slot form carries them faithfully.
      call expand_vel(uvel_slot, uvel, workf)
      call write_restart_field(nu_dump,0,workf,'ruf8','uvel',1,diag)
      call expand_vel(vvel_slot, vvel, workf)
      call write_restart_field(nu_dump,0,workf,'ruf8','vvel',1,diag)

      if (grid_ice == 'CD') then
         call expand_vel(uvelE_slot, uvelE, workf)
         call write_restart_field(nu_dump,0,workf,'ruf8','uvelE',1,diag)
         call expand_vel(vvelE_slot, vvelE, workf)
         call write_restart_field(nu_dump,0,workf,'ruf8','vvelE',1,diag)
         call expand_vel(uvelN_slot, uvelN, workf)
         call write_restart_field(nu_dump,0,workf,'ruf8','uvelN',1,diag)
         call expand_vel(vvelN_slot, vvelN, workf)
         call write_restart_field(nu_dump,0,workf,'ruf8','vvelN',1,diag)
      endif

      if (grid_ice == 'C') then
         call expand_vel(uvelE_slot, uvelE, workf)
         call write_restart_field(nu_dump,0,workf,'ruf8','uvelE',1,diag)
         call expand_vel(vvelN_slot, vvelN, workf)
         call write_restart_field(nu_dump,0,workf,'ruf8','vvelN',1,diag)
      endif

      !-----------------------------------------------------------------
      ! radiation fields
      !-----------------------------------------------------------------

      if (restart_coszen) call write_restart_field(nu_dump,0,coszen,'ruf8','coszen',1,diag)

      call write_restart_field(nu_dump,0,scale_factor,'ruf8','scale_factor',1,diag)

      call write_restart_field(nu_dump,0,swvdr,'ruf8','swvdr',1,diag)
      call write_restart_field(nu_dump,0,swvdf,'ruf8','swvdf',1,diag)
      call write_restart_field(nu_dump,0,swidr,'ruf8','swidr',1,diag)
      call write_restart_field(nu_dump,0,swidf,'ruf8','swidf',1,diag)

      !-----------------------------------------------------------------
      ! ocean stress (for bottom heat flux in thermo)
      !-----------------------------------------------------------------
      call write_restart_field(nu_dump,0,strocnxT_iavg,'ruf8','strocnxT',1,diag)
      call write_restart_field(nu_dump,0,strocnyT_iavg,'ruf8','strocnyT',1,diag)

      !-----------------------------------------------------------------
      ! internal stress
      !-----------------------------------------------------------------
      call write_restart_slot (nu_dump,stressp_1_slot,'stressp_1',diag)
      call write_restart_slot (nu_dump,stressp_3_slot,'stressp_3',diag)
      call write_restart_slot (nu_dump,stressp_2_slot,'stressp_2',diag)
      call write_restart_slot (nu_dump,stressp_4_slot,'stressp_4',diag)

      call write_restart_slot (nu_dump,stressm_1_slot,'stressm_1',diag)
      call write_restart_slot (nu_dump,stressm_3_slot,'stressm_3',diag)
      call write_restart_slot (nu_dump,stressm_2_slot,'stressm_2',diag)
      call write_restart_slot (nu_dump,stressm_4_slot,'stressm_4',diag)

      call write_restart_slot (nu_dump,stress12_1_slot,'stress12_1',diag)
      call write_restart_slot (nu_dump,stress12_3_slot,'stress12_3',diag)
      call write_restart_slot (nu_dump,stress12_2_slot,'stress12_2',diag)
      call write_restart_slot (nu_dump,stress12_4_slot,'stress12_4',diag)

      if (grid_ice == 'CD') then
         call write_restart_slot (nu_dump,stresspT_slot ,'stresspT' ,diag)
         call write_restart_slot (nu_dump,stressmT_slot ,'stressmT' ,diag)
         call write_restart_slot (nu_dump,stress12T_slot,'stress12T',diag)
         call write_restart_slot (nu_dump,stresspU_slot ,'stresspU' ,diag)
         call write_restart_slot (nu_dump,stressmU_slot ,'stressmU' ,diag)
         call write_restart_slot (nu_dump,stress12U_slot,'stress12U',diag)
      endif

      if (grid_ice == 'C') then
         call write_restart_slot (nu_dump,stresspT_slot ,'stresspT' ,diag)
         call write_restart_slot (nu_dump,stressmT_slot ,'stressmT' ,diag)
         call write_restart_slot (nu_dump,stress12U_slot,'stress12U',diag)
      endif

      !-----------------------------------------------------------------
      ! ice mask for dynamics
      !-----------------------------------------------------------------
      if (kdyn > 0) then
         !$OMP PARALLEL DO PRIVATE(iblk,i,j)
         do iblk = 1, nblocks
            do j = 1, ny_block
            do i = 1, nx_block
               work1(i,j,iblk) = c0
               if (iceUmask((j-1)*nx_block+i,iblk)) work1(i,j,iblk) = c1
            enddo
            enddo
         enddo
         !$OMP END PARALLEL DO
         call write_restart_field(nu_dump,0,work1,'ruf8','iceumask',1,diag)

         if (grid_ice == 'CD' .or. grid_ice == 'C') then

            !$OMP PARALLEL DO PRIVATE(iblk,i,j)
            do iblk = 1, nblocks
               do j = 1, ny_block
               do i = 1, nx_block
                  work1(i,j,iblk) = c0
                  if (iceNmask((j-1)*nx_block+i,iblk)) work1(i,j,iblk) = c1
               enddo
               enddo
            enddo
            !$OMP END PARALLEL DO
            call write_restart_field(nu_dump,0,work1,'ruf8','icenmask',1,diag)

            !$OMP PARALLEL DO PRIVATE(iblk,i,j)
            do iblk = 1, nblocks
               do j = 1, ny_block
               do i = 1, nx_block
                  work1(i,j,iblk) = c0
                  if (iceEmask((j-1)*nx_block+i,iblk)) work1(i,j,iblk) = c1
               enddo
               enddo
            enddo
            !$OMP END PARALLEL DO
            call write_restart_field(nu_dump,0,work1,'ruf8','iceemask',1,diag)
         endif
      else
         work1(:,:,:) = c0
         call write_restart_field(nu_dump,0,work1,'ruf8','iceumask',1,diag)
         if (grid_ice == 'CD' .or. grid_ice == 'C') then
            call write_restart_field(nu_dump,0,work1,'ruf8','icenmask',1,diag)
            call write_restart_field(nu_dump,0,work1,'ruf8','iceemask',1,diag)
         endif
      endif

      ! for mixed layer model
      if (oceanmixed_ice) then
         call write_restart_field(nu_dump,0,sst,'ruf8','sst',1,diag)
         call write_restart_field(nu_dump,0,frzmlt,'ruf8','frzmlt',1,diag)
      endif

      end subroutine dumpfile

!=======================================================================
! Expand one compressed velocity field to the block layout for the restart
! write.  The counterpart of expand_a2D in ice_history_shared: the FILE
! keeps its two-dimensional shape, the array inside the model does not, and
! this is the single place the two meet for the velocities.
!
! ⚠ The zero fill is load-bearing.  unpack_from_slots writes only cells that
! own a slot; everything else -- interior land outside mask_any -- must read
! as zero, which is what the block form holds there.  Verified equal cell by
! cell, signed zero included, on B and C grids.

      subroutine expand_vel(comp, blk, work)

      use ice_blocks, only: nx_block, ny_block
      use ice_domain, only: nblocks
      use ice_domain_size, only: max_blocks
      use ice_grid, only: dynMap, unpack_from_slots

      ! ⚠ kdyn <= 0 means init_dyn_shared never ran and comp does NOT exist.
      ! The block form does, allocated at c0 and never updated, so it is the
      ! correct answer there -- and the only one that can be read.
      real (kind=dbl_kind), dimension(:), intent(in), allocatable :: &
         comp              ! the compressed field, whole

      ! ⚠ EXPLICIT shape, not assumed.  uvel and vvel are flat
      ! (nx_block*ny_block, max_blocks) while uvelE/N and vvelE/N are
      ! (nx_block, ny_block, max_blocks) -- the two block spellings -- and
      ! sequence association is what lets one dummy take both.
      real (kind=dbl_kind), dimension(nx_block*ny_block,max_blocks), intent(in) :: &
         blk               ! the block form, for the no-dynamics case

      ! (ij, block), i and j flattened -- the shape write_restart_field takes
      real (kind=dbl_kind), dimension(:,:), intent(out) :: &
         work

      integer (kind=int_kind) :: iblk

      character(len=*), parameter :: subname = '(expand_vel)'

      if (.not. allocated(comp)) then
         work(:,:) = blk(:,:)
         return
      endif

      ! ⚠ Seeded from the block form, not c0, for the same reason as
      ! expand_cat.  The slots carry only the cells that have one; the
      ! ghost columns and the land cells on the tripole seam row do not,
      ! and the halo handler has stamped -0.0 into them on the block side.
      ! Seeding c0 left +0.0 there, which is numerically identical and
      ! bitwise not -- and which cells lack a slot depends on the block
      ! decomposition, so a padded decomposition disagreed with an exact
      ! one and bfbcomp saw it.  Slot-backed cells are overwritten below,
      ! so the slots stay authoritative wherever they exist.
      work(:,:) = blk(:,:)
      do iblk = 1, nblocks
         call unpack_from_slots(comp, &
                                dynMap(:,iblk), work(:,iblk))
      enddo

      end subroutine expand_vel

!=======================================================================
!
! Expand the category state out of the slots for the restart write.
!
! ⚠ aicen, vicen and vsnon are NOT masked here, and trcrn is -- see
! expand_trc.  The asymmetry is in the block path and predates the slots:
! dumpfile zeroes trcrn over land before writing and leaves the category
! areas and volumes alone.  Masking all four alike fails the gate at 55
! land cells per category field, which is how the asymmetry was found.
! Slotless cells need no fill beyond c0: measured on evpC with ktransport
! = -1, all 22230 of them already hold c0 in the block form.

      subroutine expand_cat(comp, blk, work)

      use ice_blocks, only: nx_block, ny_block
      use ice_domain, only: nblocks
      use ice_domain_size, only: max_blocks, ncat
      use ice_grid, only: dynMap, unpack_cat_from_slots

      ! ⚠ Absent when kdyn <= 0, exactly as in expand_vel.
      real (kind=dbl_kind), dimension(:,:), intent(in), allocatable :: &
         comp              ! the compressed field, whole, (slot,ncat)

      real (kind=dbl_kind), dimension(nx_block,ny_block,ncat,max_blocks), intent(in) :: &
         blk               ! the block form, for the no-dynamics case

      real (kind=dbl_kind), dimension(nx_block,ny_block,ncat,max_blocks), intent(out) :: &
         work

      integer (kind=int_kind) :: iblk

      character(len=*), parameter :: subname = '(expand_cat)'

      if (.not. allocated(comp)) then
         work(:,:,:,:) = blk(:,:,:,:)
         return
      endif

      ! ⚠ Seeded from the block form, not c0.  The slots carry only the
      ! cells that have one, so a land cell would otherwise be written as
      ! zero where the block path writes whatever it holds -- in a box
      ! config the initial condition, painted without consulting the land
      ! mask.  Slot-backed cells are overwritten below, so the slots stay
      ! authoritative wherever they exist.
      work(:,:,:,:) = blk(:,:,:,:)
      do iblk = 1, nblocks
         call unpack_cat_from_slots(comp, &
                                    dynMap(:,iblk), work(:,:,:,iblk))
      enddo

      end subroutine expand_cat

!=======================================================================
!
! The same for one tracer of trcrn_slot.  Indexed in place rather than
! passing trcrn_slot(:,it,:), which is a strided section and would build a
! temporary at each of the sixteen calls.

      subroutine expand_trc(comp, blk, it, work)

      use ice_blocks, only: nx_block, ny_block
      use ice_domain, only: nblocks
      use ice_domain_size, only: max_blocks, ncat
      use ice_grid, only: dynMap, tmask_slot, opmask_slot

      real (kind=dbl_kind), dimension(:,:,:), intent(in), allocatable :: &
         comp              ! the compressed field, whole, (slot,ntrcr,ncat)

      ! ⚠ The WHOLE 5-D trcrn, assumed shape.  Passing trcrn(:,:,it,:,:)
      ! instead would be a strided section and so a temporary at each of the
      ! sixteen calls; the tracer is selected inside.
      real (kind=dbl_kind), dimension(:,:,:,:,:), intent(in) :: &
         blk               ! the block form, for the no-dynamics case

      integer (kind=int_kind), intent(in) :: &
         it                ! which tracer

      real (kind=dbl_kind), dimension(nx_block,ny_block,ncat,max_blocks), intent(out) :: &
         work

      integer (kind=int_kind) :: i, j, n, iblk, m

      character(len=*), parameter :: subname = '(expand_trc)'

      if (.not. allocated(comp)) then
         work(:,:,:,:) = blk(:,:,it,:,:)
         return
      endif

      work(:,:,:,:) = c0
      do iblk = 1, nblocks
         do n = 1, ncat
         do j = 1, ny_block
         do i = 1, nx_block
            m = dynMap((j-1)*nx_block+i,iblk)
            if (m < 1) cycle
            ! ⚠ Reordered: the slot is taken first so the land test can read
            ! the compressed masks.  Same set written -- a cell with no slot
            ! was never written under the old order either.
            if (.not.tmask_slot(m) .and. .not.opmask_slot(m)) cycle
            work(i,j,n,iblk) = comp(m,it,n)
         enddo
         enddo
         enddo
      enddo

      end subroutine expand_trc


!=======================================================================
! Write one COMPRESSED field to the restart.
!
! The block layout is a file format here, not a second copy kept in step:
! the slots are the authority, and the block shape is materialised in a
! local work array at the writer and thrown away.  write_restart_field
! takes (nx_block,ny_block,ndim3,max_blocks) and the work array matches by
! sequence association, so nothing in the file changes.
!
! ⚠ The work array is zeroed first.  unpack_from_slots is intent(inout)
! and writes only cells that own a slot, so land would otherwise keep
! whatever was on the stack.  Zero is what the block arrays hold there --
! dyn_prep2 zeroes the stresses wherever iceTmask is false.

      subroutine write_restart_slot (nu, fld_s, vname, diag)

      use ice_blocks, only: nx_block, ny_block
      use ice_domain, only: nblocks
      use ice_domain_size, only: max_blocks
      use ice_grid, only: nStored_TU, dynIJ, dynBlk
      use ice_constants, only: c0

      integer (kind=int_kind), intent(in) :: nu
      real (kind=dbl_kind), dimension(:), allocatable, intent(in) :: fld_s
      character(len=*), intent(in) :: vname
      logical (kind=log_kind), intent(in) :: diag

      integer (kind=int_kind) :: is, ierr

      character(len=*), parameter :: subname = '(write_restart_slot)'

      ! Zeroed once, at allocation: dynMap is static, so the cells no slot
      ! writes are the same for every field and every dump.
      if (.not. allocated(wrk_slot)) then
         allocate(wrk_slot(nx_block,ny_block,max_blocks), stat=ierr)
         if (ierr /= 0) call abort_ice(subname//' ERROR: out of memory')
         wrk_slot(:,:,:) = c0
         wrk_flat(1:nx_block*ny_block,1:max_blocks) => wrk_slot
      endif

      ! kdyn<=0 leaves every ice_dyn_shared slot array unallocated, but the
      ! field must still appear in the restart file.  Zero is what the block
      ! arrays held on that path.
      if (allocated(fld_s)) then
         do is = 1, nStored_TU
            if (dynIJ(is) == 0) cycle      ! dead slot, owned by no cell
            wrk_flat(dynIJ(is),dynBlk(is)) = fld_s(is)
         enddo
      else
         wrk_slot(:,:,:) = c0
      endif
      call write_restart_field(nu,0,wrk_slot,'ruf8',vname,1,diag)

      end subroutine write_restart_slot


!=======================================================================

! Restarts from a dump
! author Elizabeth C. Hunke, LANL

      subroutine restartfile (ice_ic)

      use ice_boundary, only: ice_HaloUpdate_stress
      use ice_blocks, only: nghost, nx_block, ny_block, ns_boundary_type
      use ice_calendar, only: istep0, npt, calendar
      use ice_domain, only: nblocks, halo_info
      use ice_domain_size, only: nilyr, nslyr, ncat, &
          max_blocks
      use ice_dyn_shared, only: iceUmask, iceEmask, iceNmask,kdyn
      ! for the inlined stresses_to_slots below
      use ice_dyn_shared, only: &
          stressp_1_slot, stressp_2_slot, stressp_3_slot, stressp_4_slot, &
          stressm_1_slot, stressm_2_slot, stressm_3_slot, stressm_4_slot, &
          stress12_1_slot, stress12_2_slot, stress12_3_slot, stress12_4_slot, &
          stresspT_slot, stressmT_slot, stress12T_slot, &
          stresspU_slot, stressmU_slot, stress12U_slot
      use ice_grid, only: dynMap, pack_to_slots, grid_ice
      use ice_flux, only: scale_factor, swvdr, swvdf, swidr, swidf, &
          strocnxT_iavg, strocnyT_iavg, sst, frzmlt
      use ice_flux, only: coszen, Tf
      use ice_state, only: trcr_depend, aice, vice, vsno, trcr, &
          aice0, aicen, vicen, vsnon, trcrn, aice_init3d, uvel, vvel, &
          uvelE, vvelE, uvelN, vvelN, &
          trcr_base, nt_strata, n_trcr_strata
      use icepack_itd, only: cleanup_itd  !for restart_mod
      use ice_arrays_column, only: first_ice, hin_max
      use ice_flux, only: fpond, fresh, fsalt, fhocn
      use ice_flux_bgc, only: faero_ocn, fiso_ocn, flux_bio
      use ice_calendar, only: dt

      character (*), optional :: ice_ic

      ! local variables

      integer (kind=int_kind) :: &
         i, j, k, iblk, &     ! counting indices
         ntrcr, &             ! number of tracers
         ierr, &              ! allocation status
         nt_Tsfc, nt_sice, nt_qice, nt_qsno

      logical (kind=log_kind) :: &
         diag, &
         tr_aero, tr_pond_topo

      real (kind=dbl_kind), dimension (nx_block,ny_block,max_blocks) :: &
         work1

      character (len=3) :: nchar


      ! The eighteen block stresses live only for this read: the file lands
      ! here, ice_HaloUpdate_stress pairs them across a tripole cut, the
      ! ghosts are zeroed, and pack_to_slots moves them to the slot forms the
      ! solvers actually run on.  Nothing outside this routine reads them.
      real (kind=dbl_kind), dimension (:,:), allocatable :: &
         stressp_1, stressp_2, stressp_3, stressp_4, &
         stressm_1, stressm_2, stressm_3, stressm_4, &
         stress12_1, stress12_2, stress12_3, stress12_4, &
         stresspT, stressmT, stress12T, &
         stresspU, stressmU, stress12U

      character(len=*), parameter :: subname = '(restartfile)'

      call icepack_query_tracer_sizes(ntrcr_out=ntrcr)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
          file=__FILE__, line=__LINE__)

      call icepack_query_tracer_indices(nt_Tsfc_out=nt_Tsfc, nt_sice_out=nt_sice, &
           nt_qice_out=nt_qice, nt_qsno_out=nt_qsno)
      call icepack_query_tracer_flags(tr_aero_out=tr_aero, tr_pond_topo_out=tr_pond_topo)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      call init_restart_read(ice_ic)

      allocate(stressp_1 (nx_block*ny_block,max_blocks), &
               stressp_2 (nx_block*ny_block,max_blocks), &
               stressp_3 (nx_block*ny_block,max_blocks), &
               stressp_4 (nx_block*ny_block,max_blocks), &
               stressm_1 (nx_block*ny_block,max_blocks), &
               stressm_2 (nx_block*ny_block,max_blocks), &
               stressm_3 (nx_block*ny_block,max_blocks), &
               stressm_4 (nx_block*ny_block,max_blocks), &
               stress12_1(nx_block*ny_block,max_blocks), &
               stress12_2(nx_block*ny_block,max_blocks), &
               stress12_3(nx_block*ny_block,max_blocks), &
               stress12_4(nx_block*ny_block,max_blocks), &
               stresspT  (nx_block*ny_block,max_blocks), &
               stressmT  (nx_block*ny_block,max_blocks), &
               stress12T (nx_block*ny_block,max_blocks), &
               stresspU  (nx_block*ny_block,max_blocks), &
               stressmU  (nx_block*ny_block,max_blocks), &
               stress12U (nx_block*ny_block,max_blocks), stat=ierr)
      if (ierr/=0) call abort_ice(subname//' ERROR: Out of memory')
      stressp_1 = c0 ; stressp_2 = c0 ; stressp_3 = c0 ; stressp_4 = c0
      stressm_1 = c0 ; stressm_2 = c0 ; stressm_3 = c0 ; stressm_4 = c0
      stress12_1 = c0; stress12_2 = c0; stress12_3 = c0; stress12_4 = c0
      stresspT = c0  ; stressmT = c0  ; stress12T = c0
      stresspU = c0  ; stressmU = c0  ; stress12U = c0

      call calendar()

      diag = .true.

      !-----------------------------------------------------------------
      ! state variables
      ! Tsfc is the only tracer read in this file.  All other
      ! tracers are in their own dump/restart files.
      !-----------------------------------------------------------------
      if (my_task == master_task) &
           write(nu_diag,*) ' min/max area, vol ice, vol snow, Tsfc'

      call read_restart_field(nu_restart,0,aicen,'ruf8', &
              'aicen',ncat,diag,field_loc_center, field_type_scalar)
      call read_restart_field(nu_restart,0,vicen,'ruf8', &
              'vicen',ncat,diag,field_loc_center, field_type_scalar)
      call read_restart_field(nu_restart,0,vsnon,'ruf8', &
              'vsnon',ncat,diag,field_loc_center, field_type_scalar)
      call read_restart_field(nu_restart,0,trcrn(:,:,nt_Tsfc,:,:),'ruf8', &
              'Tsfcn',ncat,diag,field_loc_center, field_type_scalar)

      if (my_task == master_task) &
         write(nu_diag,*) 'min/max sice for each layer'
      do k=1,nilyr
         write(nchar,'(i3.3)') k
         call read_restart_field(nu_restart,0,trcrn(:,:,nt_sice+k-1,:,:),'ruf8', &
              'sice'//trim(nchar),ncat,diag,field_loc_center,field_type_scalar)
      enddo

      if (my_task == master_task) &
         write(nu_diag,*) 'min/max qice for each layer'
      do k=1,nilyr
         write(nchar,'(i3.3)') k
         call read_restart_field(nu_restart,0,trcrn(:,:,nt_qice+k-1,:,:),'ruf8', &
              'qice'//trim(nchar),ncat,diag,field_loc_center,field_type_scalar)
      enddo

      if (my_task == master_task) &
         write(nu_diag,*) 'min/max qsno for each layer'
      do k=1,nslyr
         write(nchar,'(i3.3)') k
         call read_restart_field(nu_restart,0,trcrn(:,:,nt_qsno+k-1,:,:),'ruf8', &
              'qsno'//trim(nchar),ncat,diag,field_loc_center,field_type_scalar)
      enddo

      !-----------------------------------------------------------------
      ! velocity
      !-----------------------------------------------------------------
      if (my_task == master_task) &
           write(nu_diag,*) 'min/max velocity components'

      call read_restart_field(nu_restart,0,uvel,'ruf8', &
           'uvel',1,diag,field_loc_NEcorner, field_type_vector)
      call read_restart_field(nu_restart,0,vvel,'ruf8', &
           'vvel',1,diag,field_loc_NEcorner, field_type_vector)

      if (grid_ice == 'CD') then
         if (query_field(nu_restart,'uvelE')) &
            call read_restart_field(nu_restart,0,uvelE,'ruf8', &
                 'uvelE',1,diag,field_loc_Eface, field_type_vector)
         if (query_field(nu_restart,'vvelE')) &
            call read_restart_field(nu_restart,0,vvelE,'ruf8', &
                 'vvelE',1,diag,field_loc_Eface, field_type_vector)
         if (query_field(nu_restart,'uvelN')) &
            call read_restart_field(nu_restart,0,uvelN,'ruf8', &
                 'uvelN',1,diag,field_loc_Nface, field_type_vector)
         if (query_field(nu_restart,'vvelN')) &
            call read_restart_field(nu_restart,0,vvelN,'ruf8', &
                 'vvelN',1,diag,field_loc_Nface, field_type_vector)
      endif

      if (grid_ice == 'C') then
         if (query_field(nu_restart,'uvelE')) &
            call read_restart_field(nu_restart,0,uvelE,'ruf8', &
                 'uvelE',1,diag,field_loc_Eface, field_type_vector)
         if (query_field(nu_restart,'vvelN')) &
            call read_restart_field(nu_restart,0,vvelN,'ruf8', &
                 'vvelN',1,diag,field_loc_Nface, field_type_vector)
      endif

      !-----------------------------------------------------------------
      ! radiation fields
      !-----------------------------------------------------------------

      if (my_task == master_task) &
         write(nu_diag,*) 'radiation fields'

      if (restart_coszen) call read_restart_field(nu_restart,0,coszen,'ruf8', &
           'coszen',1,diag)
      call read_restart_field(nu_restart,0,scale_factor,'ruf8', &
           'scale_factor',1,diag, field_loc_center, field_type_scalar)
      call read_restart_field(nu_restart,0,swvdr,'ruf8', &
           'swvdr',1,diag,field_loc_center, field_type_scalar)
      call read_restart_field(nu_restart,0,swvdf,'ruf8', &
           'swvdf',1,diag,field_loc_center, field_type_scalar)
      call read_restart_field(nu_restart,0,swidr,'ruf8', &
           'swidr',1,diag,field_loc_center, field_type_scalar)
      call read_restart_field(nu_restart,0,swidf,'ruf8', &
           'swidf',1,diag,field_loc_center, field_type_scalar)

      !-----------------------------------------------------------------
      ! ocean stress
      !-----------------------------------------------------------------
      if (my_task == master_task) &
           write(nu_diag,*) 'min/max ocean stress components'

      call read_restart_field(nu_restart,0,strocnxT_iavg,'ruf8', &
           'strocnxT',1,diag,field_loc_center, field_type_vector)
      call read_restart_field(nu_restart,0,strocnyT_iavg,'ruf8', &
           'strocnyT',1,diag,field_loc_center, field_type_vector)

      !-----------------------------------------------------------------
      ! internal stress
      ! The stress tensor must be read and scattered in pairs in order
      ! to properly match corner values across a tripole grid cut.
      !-----------------------------------------------------------------
      if (my_task == master_task) write(nu_diag,*) &
           'internal stress components'

      call read_restart_field(nu_restart,0,stressp_1,'ruf8', &
           'stressp_1',1,diag,field_loc_center,field_type_scalar) ! stressp_1
      call read_restart_field(nu_restart,0,stressp_3,'ruf8', &
           'stressp_3',1,diag,field_loc_center,field_type_scalar) ! stressp_3
      call read_restart_field(nu_restart,0,stressp_2,'ruf8', &
           'stressp_2',1,diag,field_loc_center,field_type_scalar) ! stressp_2
      call read_restart_field(nu_restart,0,stressp_4,'ruf8', &
           'stressp_4',1,diag,field_loc_center,field_type_scalar) ! stressp_4

      call read_restart_field(nu_restart,0,stressm_1,'ruf8', &
           'stressm_1',1,diag,field_loc_center,field_type_scalar) ! stressm_1
      call read_restart_field(nu_restart,0,stressm_3,'ruf8', &
           'stressm_3',1,diag,field_loc_center,field_type_scalar) ! stressm_3
      call read_restart_field(nu_restart,0,stressm_2,'ruf8', &
           'stressm_2',1,diag,field_loc_center,field_type_scalar) ! stressm_2
      call read_restart_field(nu_restart,0,stressm_4,'ruf8', &
           'stressm_4',1,diag,field_loc_center,field_type_scalar) ! stressm_4

      call read_restart_field(nu_restart,0,stress12_1,'ruf8', &
           'stress12_1',1,diag,field_loc_center,field_type_scalar) ! stress12_1
      call read_restart_field(nu_restart,0,stress12_3,'ruf8', &
           'stress12_3',1,diag,field_loc_center,field_type_scalar) ! stress12_1

      call read_restart_field(nu_restart,0,stress12_2,'ruf8', &
           'stress12_2',1,diag,field_loc_center,field_type_scalar) ! stress12_2
      call read_restart_field(nu_restart,0,stress12_4,'ruf8', &
           'stress12_4',1,diag,field_loc_center,field_type_scalar) ! stress12_4

      if (grid_ice == 'CD' .or. grid_ice == 'C') then
         if (query_field(nu_restart,'stresspT')) &
            call read_restart_field(nu_restart,0,stresspT,'ruf8', &
               'stresspT' ,1,diag,field_loc_center,field_type_scalar) ! stresspT
         if (query_field(nu_restart,'stressmT')) &
            call read_restart_field(nu_restart,0,stressmT,'ruf8', &
               'stressmT' ,1,diag,field_loc_center,field_type_scalar) ! stressmT
         if (query_field(nu_restart,'stress12T')) &
            call read_restart_field(nu_restart,0,stress12T,'ruf8', &
               'stress12T',1,diag,field_loc_center,field_type_scalar) ! stress12T
         if (query_field(nu_restart,'stresspU')) &
            call read_restart_field(nu_restart,0,stresspU,'ruf8', &
               'stresspU' ,1,diag,field_loc_NEcorner,field_type_scalar) ! stresspU
         if (query_field(nu_restart,'stressmU')) &
            call read_restart_field(nu_restart,0,stressmU,'ruf8', &
               'stressmU' ,1,diag,field_loc_NEcorner,field_type_scalar) ! stressmU
         if (query_field(nu_restart,'stress12U')) &
            call read_restart_field(nu_restart,0,stress12U,'ruf8', &
               'stress12U',1,diag,field_loc_NEcorner,field_type_scalar) ! stress12U
      endif

      if (trim(ns_boundary_type) == 'tripole' .or. &
          trim(ns_boundary_type) == 'tripoleT') then
         call ice_HaloUpdate_stress(stressp_1, stressp_3, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressp_3, stressp_1, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressp_2, stressp_4, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressp_4, stressp_2, halo_info, &
                                    field_loc_center,  field_type_scalar)

         call ice_HaloUpdate_stress(stressm_1, stressm_3, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressm_3, stressm_1, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressm_2, stressm_4, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressm_4, stressm_2, halo_info, &
                                    field_loc_center,  field_type_scalar)

         call ice_HaloUpdate_stress(stress12_1, stress12_3, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stress12_3, stress12_1, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stress12_2, stress12_4, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stress12_4, stress12_2, halo_info, &
                                    field_loc_center,  field_type_scalar)
         ! TODO: CD-grid
      endif

      !-----------------------------------------------------------------
      ! ice mask for dynamics
      !-----------------------------------------------------------------
      if (kdyn > 0) then

         if (my_task == master_task) &
             write(nu_diag,*) 'ice mask for dynamics'
         if (query_field(nu_restart,'iceumask')) then
            call read_restart_field(nu_restart,0,work1,'ruf8', &
                'iceumask',1,diag,field_loc_center, field_type_scalar)

            iceUmask(:,:) = .false.
            !$OMP PARALLEL DO PRIVATE(iblk,i,j)
            do iblk = 1, nblocks
               do j = 1, ny_block
               do i = 1, nx_block
                  if (work1(i,j,iblk) > p5) iceUmask((j-1)*nx_block+i,iblk) = .true.
               enddo
               enddo
            enddo
            !$OMP END PARALLEL DO
         endif
         if (grid_ice == 'CD' .or. grid_ice == 'C') then

            if (query_field(nu_restart,'icenmask')) then
               call read_restart_field(nu_restart,0,work1,'ruf8', &
                    'icenmask',1,diag,field_loc_center, field_type_scalar)

               iceNmask(:,:) = .false.
               !$OMP PARALLEL DO PRIVATE(iblk,i,j)
               do iblk = 1, nblocks
                  do j = 1, ny_block
                  do i = 1, nx_block
                     if (work1(i,j,iblk) > p5) iceNmask((j-1)*nx_block+i,iblk) = .true.
                  enddo
                  enddo
               enddo
               !$OMP END PARALLEL DO
            endif

            if (query_field(nu_restart,'iceemask')) then
               call read_restart_field(nu_restart,0,work1,'ruf8', &
                    'iceemask',1,diag,field_loc_center, field_type_scalar)

               iceEmask(:,:) = .false.
               !$OMP PARALLEL DO PRIVATE(iblk,i,j)
               do iblk = 1, nblocks
                  do j = 1, ny_block
                  do i = 1, nx_block
                     if (work1(i,j,iblk) > p5) iceEmask((j-1)*nx_block+i,iblk) = .true.
                  enddo
                  enddo
               enddo
               !$OMP END PARALLEL DO
            endif
         endif
      else
         if (my_task == master_task) &
            write(nu_diag,*) 'ice mask for dynamics - not used, however mandatory to read in binary files'
         if (query_field(nu_restart,'iceumask')) then
            call read_restart_field(nu_restart,0,work1,'ruf8', &
               'iceumask',1,diag,field_loc_center, field_type_scalar)
         endif
         if (grid_ice == 'CD' .or. grid_ice == 'C') then
            if (query_field(nu_restart,'icenmask')) then
               call read_restart_field(nu_restart,0,work1,'ruf8', &
                    'icenmask',1,diag,field_loc_center, field_type_scalar)
            endif
            if (query_field(nu_restart,'iceemask')) then
               call read_restart_field(nu_restart,0,work1,'ruf8', &
                    'iceemask',1,diag,field_loc_center, field_type_scalar)
            endif
         endif
      endif

      ! set Tsfcn to c0 on land
      !$OMP PARALLEL DO PRIVATE(iblk,i,j)
      do iblk = 1, nblocks
         do j = 1, ny_block
         do i = 1, nx_block
            if (.not.tmask((j-1)*nx_block+i,iblk) .and. .not.opmask((j-1)*nx_block+i,iblk)) trcrn(i,j,nt_Tsfc,:,iblk) = c0
         enddo
         enddo
      enddo
      !$OMP END PARALLEL DO

      ! for mixed layer model
      if (oceanmixed_ice) then

         if (my_task == master_task) &
              write(nu_diag,*) 'min/max sst, frzmlt'

         call read_restart_field(nu_restart,0,sst,'ruf8', &
              'sst',1,diag,field_loc_center, field_type_scalar)
         call read_restart_field(nu_restart,0,frzmlt,'ruf8', &
              'frzmlt',1,diag,field_loc_center, field_type_scalar)
      endif

      !-----------------------------------------------------------------
      ! Ensure unused stress values in west and south ghost cells are 0
      !-----------------------------------------------------------------
      !$OMP PARALLEL DO PRIVATE(iblk,i,j)
      do iblk = 1, nblocks
         do j = 1, nghost
         do i = 1, nx_block
            stressp_1 ((j-1)*nx_block+i,iblk) = c0
            stressp_2 ((j-1)*nx_block+i,iblk) = c0
            stressp_3 ((j-1)*nx_block+i,iblk) = c0
            stressp_4 ((j-1)*nx_block+i,iblk) = c0
            stressm_1 ((j-1)*nx_block+i,iblk) = c0
            stressm_2 ((j-1)*nx_block+i,iblk) = c0
            stressm_3 ((j-1)*nx_block+i,iblk) = c0
            stressm_4 ((j-1)*nx_block+i,iblk) = c0
            stress12_1((j-1)*nx_block+i,iblk) = c0
            stress12_2((j-1)*nx_block+i,iblk) = c0
            stress12_3((j-1)*nx_block+i,iblk) = c0
            stress12_4((j-1)*nx_block+i,iblk) = c0
         enddo
         enddo
         do j = 1, ny_block
         do i = 1, nghost
            stressp_1 ((j-1)*nx_block+i,iblk) = c0
            stressp_2 ((j-1)*nx_block+i,iblk) = c0
            stressp_3 ((j-1)*nx_block+i,iblk) = c0
            stressp_4 ((j-1)*nx_block+i,iblk) = c0
            stressm_1 ((j-1)*nx_block+i,iblk) = c0
            stressm_2 ((j-1)*nx_block+i,iblk) = c0
            stressm_3 ((j-1)*nx_block+i,iblk) = c0
            stressm_4 ((j-1)*nx_block+i,iblk) = c0
            stress12_1((j-1)*nx_block+i,iblk) = c0
            stress12_2((j-1)*nx_block+i,iblk) = c0
            stress12_3((j-1)*nx_block+i,iblk) = c0
            stress12_4((j-1)*nx_block+i,iblk) = c0
         enddo
         enddo
         ! TODO: CD-grid ?
      enddo
      !$OMP END PARALLEL DO

      ! the block arrays now hold the file values; the dynamics runs on
      ! the slot copies, so seed those from them
      ! stresses_to_slots, inlined: the block arrays above are local to
      ! this routine now, so a module procedure cannot see them.
      ! ⚠ kdyn <= 0 means init_dyn_shared never ran, so the slot copies do
      ! not exist.  The block arrays are allocated and zeroed by alloc_flux
      ! regardless, which is exactly what the restart carried before the
      ! stresses moved, so there is nothing to convert either way.
      if (.not. allocated(stressp_1_slot)) return

      !$OMP PARALLEL DO PRIVATE(iblk) SCHEDULE(runtime)
      do iblk = 1, nblocks
         call pack_to_slots(stressp_1(:,iblk), dynMap(:,iblk), &
                            stressp_1_slot)
         call pack_to_slots(stressp_2(:,iblk), dynMap(:,iblk), &
                            stressp_2_slot)
         call pack_to_slots(stressp_3(:,iblk), dynMap(:,iblk), &
                            stressp_3_slot)
         call pack_to_slots(stressp_4(:,iblk), dynMap(:,iblk), &
                            stressp_4_slot)
         call pack_to_slots(stressm_1(:,iblk), dynMap(:,iblk), &
                            stressm_1_slot)
         call pack_to_slots(stressm_2(:,iblk), dynMap(:,iblk), &
                            stressm_2_slot)
         call pack_to_slots(stressm_3(:,iblk), dynMap(:,iblk), &
                            stressm_3_slot)
         call pack_to_slots(stressm_4(:,iblk), dynMap(:,iblk), &
                            stressm_4_slot)
         call pack_to_slots(stress12_1(:,iblk), dynMap(:,iblk), &
                            stress12_1_slot)
         call pack_to_slots(stress12_2(:,iblk), dynMap(:,iblk), &
                            stress12_2_slot)
         call pack_to_slots(stress12_3(:,iblk), dynMap(:,iblk), &
                            stress12_3_slot)
         call pack_to_slots(stress12_4(:,iblk), dynMap(:,iblk), &
                            stress12_4_slot)
      enddo
      !$OMP END PARALLEL DO

      ! The C and CD stresses, the same way.  EVP used to seed these from
      ! the block arrays on EVERY step and write them back again, a round
      ! trip whose only reader was its own next entry pack.  Seeding them
      ! here once, as the B-grid twelve already were, is what let that go.
      if (grid_ice == 'C' .or. grid_ice == 'CD') then
         !$OMP PARALLEL DO PRIVATE(iblk) SCHEDULE(runtime)
         do iblk = 1, nblocks
            call pack_to_slots(stresspT (:,iblk), dynMap(:,iblk), &
                               stresspT_slot)
            call pack_to_slots(stressmT (:,iblk), dynMap(:,iblk), &
                               stressmT_slot)
            call pack_to_slots(stress12T(:,iblk), dynMap(:,iblk), &
                               stress12T_slot)
            call pack_to_slots(stresspU (:,iblk), dynMap(:,iblk), &
                               stresspU_slot)
            call pack_to_slots(stressmU (:,iblk), dynMap(:,iblk), &
                               stressmU_slot)
            call pack_to_slots(stress12U(:,iblk), dynMap(:,iblk), &
                               stress12U_slot)
         enddo
         !$OMP END PARALLEL DO
      endif


      !-----------------------------------------------------------------
      ! Ensure ice is binned in correct categories
      ! (should not be necessary unless restarting from a run with
      !  different category boundaries).
      !
      ! If called, this subroutine does not give exact restart.
      !-----------------------------------------------------------------
!!!      call cleanup_itd

      !-----------------------------------------------------------------
      ! compute aggregate ice state and open water area
      !-----------------------------------------------------------------

      !$OMP PARALLEL DO PRIVATE(iblk,i,j)
      do iblk = 1, nblocks

      do j = 1, ny_block
      do i = 1, nx_block
         if (tmask((j-1)*nx_block+i,iblk) .or. opmask((j-1)*nx_block+i,iblk)) &
            call icepack_aggregate(aicen = aicen(i,j,:,iblk),     &
                                   trcrn = trcrn(i,j,:,:,iblk),   &
                                   vicen = vicen(i,j,:,iblk),     &
                                   vsnon = vsnon(i,j,:,iblk),     &
                                   aice  = aice (i,j,  iblk),     &
                                   trcr  = trcr (i,j,:,iblk),     &
                                   vice  = vice (i,j,  iblk),     &
                                   vsno  = vsno (i,j,  iblk),     &
                                   aice0 = aice0(i,j,  iblk),     &
                                   trcr_depend   = trcr_depend,   &
                                   trcr_base     = trcr_base,     &
                                   n_trcr_strata = n_trcr_strata, &
                                   nt_strata     = nt_strata,     &
                                   Tf            = Tf(i,j,iblk))

         aice_init3d(i,j,iblk) = aice(i,j,iblk)
      enddo
      enddo

      enddo
      !$OMP END PARALLEL DO

      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      ! if runid is bering then need to correct npt for istep0
      if (trim(runid) == 'bering') then
         npt = npt - istep0
      endif

      !-----------------------------------------------------------------
      ! update concentration from a file
      !-----------------------------------------------------------------
      if (restart_mod /= "none") then

         select case (trim(restart_mod))

         case('adjust_aice')
            call direct_adjust_aice

         case('adjust_aice_test')
            call direct_adjust_aice(test=.true.)

         case default
            call abort_ice(subname//'ERROR: unsupported restart_mod='//trim(restart_mod), &
               file=__FILE__, line=__LINE__)

         end select

         !-----------------------------------------------------------------
         ! Ensure ice is binned in correct categories
         !-----------------------------------------------------------------
         do iblk = 1, nblocks
            do j = 1, ny_block
            do i = 1, nx_block
               if (tmask((j-1)*nx_block+i,iblk)) then

                  call cleanup_itd(dt,    hin_max,             &
                       aicen(i,j,:,iblk), trcrn(i,j,:,:,iblk), &
                       vicen(i,j,:,iblk), vsnon(i,j,:,  iblk), &
                       aice0(i,j,  iblk),  aice(i,j,    iblk), &
                       tr_aero,           tr_pond_topo,        &
                       first_ice(i,j,:,iblk),                  &
                       trcr_depend,       trcr_base,           &
                       n_trcr_strata,     nt_strata,           &
                       fpond     =     fpond(i,j,  iblk),      &
                       fresh     =     fresh(i,j,  iblk),      &
                       fsalt     =     fsalt(i,j,  iblk),      &
                       fhocn     =     fhocn(i,j,  iblk),      &
                       faero_ocn = faero_ocn(i,j,:,iblk),      &
                       fiso_ocn  =  fiso_ocn(i,j,:,iblk),      &
                       flux_bio  =  flux_bio(i,j,:,iblk),      &
                       Tf        =        Tf(i,j,  iblk),      &
                       limit_aice = .true. )

                  call icepack_aggregate( &
                                   aicen = aicen(i,j,:,iblk),     &
                                   trcrn = trcrn(i,j,:,:,iblk),   &
                                   vicen = vicen(i,j,:,iblk),     &
                                   vsnon = vsnon(i,j,:,iblk),     &
                                   aice  = aice (i,j,  iblk),     &
                                   trcr  = trcr (i,j,:,iblk),     &
                                   vice  = vice (i,j,  iblk),     &
                                   vsno  = vsno (i,j,  iblk),     &
                                   aice0 = aice0(i,j,  iblk),     &
                                   trcr_depend   = trcr_depend,   &
                                   trcr_base     = trcr_base,     &
                                   n_trcr_strata = n_trcr_strata, &
                                   nt_strata     = nt_strata,     &
                                   Tf            = Tf(i,j,iblk))

                  aice_init3d(i,j,iblk) = aice(i,j,iblk)

               endif  ! tmask
            enddo     ! i
            enddo     ! j
         enddo        ! iblk

      endif !restart_mod

      end subroutine restartfile

!=======================================================================

! Restarts from a CICE v4.1 (binary) dump
! author Elizabeth C. Hunke, LANL

      subroutine restartfile_v4 (ice_ic)

      use ice_boundary, only: ice_HaloUpdate_stress
      use ice_broadcast, only: broadcast_scalar
      use ice_blocks, only: nghost, nx_block, ny_block, ns_boundary_type
      use ice_calendar, only: istep0, istep1, timesecs, calendar, npt, &
          set_date_from_timesecs
      use ice_domain, only: nblocks, halo_info
      use ice_domain_size, only: nilyr, nslyr, ncat, nx_global, ny_global, &
          max_blocks
      use ice_dyn_shared, only: iceUmask
      use ice_flux, only: scale_factor, swvdr, swvdf, swidr, swidf, &
          strocnxT_iavg, strocnyT_iavg, sst, frzmlt, Tf
      use ice_read_write, only: ice_open, ice_read
      use ice_state, only: trcr_depend, aice, vice, vsno, trcr, &
          aice0, aicen, vicen, vsnon, trcrn, aice_init3d, uvel, vvel, &
          trcr_base, nt_strata, n_trcr_strata

      character (*), optional :: ice_ic

      ! local variables

      integer (kind=int_kind) :: &
         i, j, k, n, iblk, &     ! counting indices
         ntrcr, &                ! number of tracers
         nt_Tsfc, nt_sice, nt_qice, nt_qsno, &
         ierr, &                 ! allocation status
         iignore                 ! dummy variable

      real (kind=real_kind) :: &
         rignore                 ! dummy variable

      character(len=char_len_long) :: &
         filename, filename0

      logical (kind=log_kind) :: &
         diag

      real (kind=dbl_kind), dimension (nx_block,ny_block,max_blocks) :: &
         work1

      real (kind=dbl_kind) :: &
         time_forc      ! historic, now local

      ! Block stresses for the duration of this read only -- see restartfile.
      ! ⚠ This is the CICE v4 legacy reader and it is commented out in every
      ! driver; note that unlike restartfile it never packed these to the
      ! slot forms, so a v4 restart would not seed them.
      real (kind=dbl_kind), dimension (:,:), allocatable :: &
         stressp_1, stressp_2, stressp_3, stressp_4, &
         stressm_1, stressm_2, stressm_3, stressm_4, &
         stress12_1, stress12_2, stress12_3, stress12_4

      character(len=*), parameter :: subname = '(restartfile_v4)'

      allocate(stressp_1 (nx_block*ny_block,max_blocks), &
               stressp_2 (nx_block*ny_block,max_blocks), &
               stressp_3 (nx_block*ny_block,max_blocks), &
               stressp_4 (nx_block*ny_block,max_blocks), &
               stressm_1 (nx_block*ny_block,max_blocks), &
               stressm_2 (nx_block*ny_block,max_blocks), &
               stressm_3 (nx_block*ny_block,max_blocks), &
               stressm_4 (nx_block*ny_block,max_blocks), &
               stress12_1(nx_block*ny_block,max_blocks), &
               stress12_2(nx_block*ny_block,max_blocks), &
               stress12_3(nx_block*ny_block,max_blocks), &
               stress12_4(nx_block*ny_block,max_blocks), stat=ierr)
      if (ierr/=0) call abort_ice(subname//' ERROR: Out of memory')
      stressp_1 = c0 ; stressp_2 = c0 ; stressp_3 = c0 ; stressp_4 = c0
      stressm_1 = c0 ; stressm_2 = c0 ; stressm_3 = c0 ; stressm_4 = c0
      stress12_1 = c0; stress12_2 = c0; stress12_3 = c0; stress12_4 = c0

      call icepack_query_tracer_sizes(ntrcr_out=ntrcr)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
          file=__FILE__, line=__LINE__)

      call icepack_query_tracer_indices(nt_Tsfc_out=nt_Tsfc, nt_sice_out=nt_sice, &
           nt_qice_out=nt_qice, nt_qsno_out=nt_qsno)
      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      if (present(ice_ic)) then
         filename = ice_ic
      elseif (my_task == master_task) then
         open(nu_rst_pointer,file=pointer_file)
         read(nu_rst_pointer,'(a)') filename0
         filename = trim(filename0)
         close(nu_rst_pointer)
         write(nu_diag,*) 'Read ',pointer_file(1:lenstr(pointer_file))
      endif

      call ice_open(nu_restart,filename,0)

      if (my_task == master_task) &
         write(nu_diag,*) 'Using restart dump=', trim(filename)

      if (use_restart_time) then

         if (my_task == master_task) then
            read (nu_restart) istep0,timesecs,time_forc
            write(nu_diag,*) 'Restart read at istep=',istep0,timesecs
         endif
         call broadcast_scalar(istep0,master_task)
         istep1 = istep0
         call broadcast_scalar(timesecs,master_task)
!         call broadcast_scalar(time_forc,master_task)
         call set_date_from_timesecs(timesecs)
         call calendar()

      else

         if (my_task == master_task) &
            read (nu_restart) iignore,rignore,rignore

      endif

      diag = .true.     ! write min/max diagnostics for field

      !-----------------------------------------------------------------
      ! state variables
      ! Tsfc is the only tracer read in this file.  All other
      ! tracers are in their own dump/restart files.
      !-----------------------------------------------------------------
      do n=1,ncat
         if (my_task == master_task) &
              write(nu_diag,*) 'cat ',n, &
                               ' min/max area, vol ice, vol snow, Tsfc'

         call ice_read(nu_restart,0,aicen(:,:,n,:),'ruf8',diag, &
                       field_loc_center, field_type_scalar)
         call ice_read(nu_restart,0,vicen(:,:,n,:),'ruf8',diag, &
                       field_loc_center, field_type_scalar)
         call ice_read(nu_restart,0,vsnon(:,:,n,:),'ruf8',diag, &
                       field_loc_center, field_type_scalar)
         call ice_read(nu_restart,0,trcrn(:,:,nt_Tsfc,n,:),'ruf8',diag, &
                       field_loc_center, field_type_scalar)

         if (my_task == master_task) &
              write(nu_diag,*) 'cat ',n, 'min/max sice for each layer'
         do k=1,nilyr
            call ice_read(nu_restart,0,trcrn(:,:,nt_sice+k-1,n,:),'ruf8',diag, &
                          field_loc_center, field_type_scalar)
         enddo

         if (my_task == master_task) &
              write(nu_diag,*) 'cat ',n, 'min/max qice for each layer'
         do k=1,nilyr
            call ice_read(nu_restart,0,trcrn(:,:,nt_qice+k-1,n,:),'ruf8',diag, &
                          field_loc_center, field_type_scalar)
         enddo

         if (my_task == master_task) &
              write(nu_diag,*) 'cat ',n, 'min/max qsno for each layer'
         do k=1,nslyr
            call ice_read(nu_restart,0,trcrn(:,:,nt_qsno+k-1,n,:),'ruf8',diag, &
                          field_loc_center, field_type_scalar)
         enddo
      enddo ! ncat

      !-----------------------------------------------------------------
      ! velocity
      !-----------------------------------------------------------------
      if (my_task == master_task) &
           write(nu_diag,*) 'min/max velocity components'

      call ice_read(nu_restart,0,uvel,'ruf8',diag, &
                       field_loc_NEcorner, field_type_vector)
      call ice_read(nu_restart,0,vvel,'ruf8',diag, &
                       field_loc_NEcorner, field_type_vector)

      !-----------------------------------------------------------------
      ! radiation fields
      !-----------------------------------------------------------------

      if (my_task == master_task) &
         write(nu_diag,*) 'radiation fields'

      call ice_read(nu_restart,0,scale_factor,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,swvdr,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,swvdf,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,swidr,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,swidf,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      !-----------------------------------------------------------------
      ! ocean stress
      !-----------------------------------------------------------------
      if (my_task == master_task) &
           write(nu_diag,*) 'min/max ocean stress components'

      call ice_read(nu_restart,0,strocnxT_iavg,'ruf8',diag, &
                       field_loc_center, field_type_vector)
      call ice_read(nu_restart,0,strocnyT_iavg,'ruf8',diag, &
                       field_loc_center, field_type_vector)

      !-----------------------------------------------------------------
      ! internal stress
      ! The stress tensor must be read and scattered in pairs in order
      ! to properly match corner values across a tripole grid cut.
      !-----------------------------------------------------------------
      if (my_task == master_task) write(nu_diag,*) &
           'internal stress components'

      call ice_read(nu_restart,0,stressp_1,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,stressp_3,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      call ice_read(nu_restart,0,stressp_2,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,stressp_4,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      call ice_read(nu_restart,0,stressm_1,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,stressm_3,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      call ice_read(nu_restart,0,stressm_2,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,stressm_4,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      call ice_read(nu_restart,0,stress12_1,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,stress12_3,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      call ice_read(nu_restart,0,stress12_2,'ruf8',diag, &
                    field_loc_center, field_type_scalar)
      call ice_read(nu_restart,0,stress12_4,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      if (trim(ns_boundary_type) == 'tripole' .or. &
          trim(ns_boundary_type) == 'tripoleT') then
         call ice_HaloUpdate_stress(stressp_1, stressp_3, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressp_3, stressp_1, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressp_2, stressp_4, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressp_4, stressp_2, halo_info, &
                                    field_loc_center,  field_type_scalar)

         call ice_HaloUpdate_stress(stressm_1, stressm_3, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressm_3, stressm_1, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressm_2, stressm_4, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stressm_4, stressm_2, halo_info, &
                                    field_loc_center,  field_type_scalar)

         call ice_HaloUpdate_stress(stress12_1, stress12_3, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stress12_3, stress12_1, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stress12_2, stress12_4, halo_info, &
                                    field_loc_center,  field_type_scalar)
         call ice_HaloUpdate_stress(stress12_4, stress12_2, halo_info, &
                                    field_loc_center,  field_type_scalar)
         ! TODO: CD-grid
      endif

      !-----------------------------------------------------------------
      ! ice mask for dynamics
      !-----------------------------------------------------------------
      if (my_task == master_task) &
           write(nu_diag,*) 'ice mask for dynamics'

      call ice_read(nu_restart,0,work1,'ruf8',diag, &
                    field_loc_center, field_type_scalar)

      iceUmask(:,:) = .false.
      !$OMP PARALLEL DO PRIVATE(iblk,i,j)
      do iblk = 1, nblocks
         do j = 1, ny_block
         do i = 1, nx_block
            if (work1(i,j,iblk) > p5) iceUmask((j-1)*nx_block+i,iblk) = .true.
         enddo
         enddo
      enddo
      !$OMP END PARALLEL DO

      ! for mixed layer model
      if (oceanmixed_ice) then

         if (my_task == master_task) &
              write(nu_diag,*) 'min/max sst, frzmlt'

         call ice_read(nu_restart,0,sst,'ruf8',diag, &
                       field_loc_center, field_type_scalar)
         call ice_read(nu_restart,0,frzmlt,'ruf8',diag, &
                       field_loc_center, field_type_scalar)
      endif

      if (my_task == master_task) close(nu_restart)

      !-----------------------------------------------------------------
      ! Ensure unused stress values in west and south ghost cells are 0
      !-----------------------------------------------------------------
      !$OMP PARALLEL DO PRIVATE(iblk,i,j)
      do iblk = 1, nblocks
         do j = 1, nghost
         do i = 1, nx_block
            stressp_1 ((j-1)*nx_block+i,iblk) = c0
            stressp_2 ((j-1)*nx_block+i,iblk) = c0
            stressp_3 ((j-1)*nx_block+i,iblk) = c0
            stressp_4 ((j-1)*nx_block+i,iblk) = c0
            stressm_1 ((j-1)*nx_block+i,iblk) = c0
            stressm_2 ((j-1)*nx_block+i,iblk) = c0
            stressm_3 ((j-1)*nx_block+i,iblk) = c0
            stressm_4 ((j-1)*nx_block+i,iblk) = c0
            stress12_1((j-1)*nx_block+i,iblk) = c0
            stress12_2((j-1)*nx_block+i,iblk) = c0
            stress12_3((j-1)*nx_block+i,iblk) = c0
            stress12_4((j-1)*nx_block+i,iblk) = c0
         enddo
         enddo
         do j = 1, ny_block
         do i = 1, nghost
            stressp_1 ((j-1)*nx_block+i,iblk) = c0
            stressp_2 ((j-1)*nx_block+i,iblk) = c0
            stressp_3 ((j-1)*nx_block+i,iblk) = c0
            stressp_4 ((j-1)*nx_block+i,iblk) = c0
            stressm_1 ((j-1)*nx_block+i,iblk) = c0
            stressm_2 ((j-1)*nx_block+i,iblk) = c0
            stressm_3 ((j-1)*nx_block+i,iblk) = c0
            stressm_4 ((j-1)*nx_block+i,iblk) = c0
            stress12_1((j-1)*nx_block+i,iblk) = c0
            stress12_2((j-1)*nx_block+i,iblk) = c0
            stress12_3((j-1)*nx_block+i,iblk) = c0
            stress12_4((j-1)*nx_block+i,iblk) = c0
         enddo
         enddo
      enddo
      !$OMP END PARALLEL DO

      !-----------------------------------------------------------------
      ! Ensure ice is binned in correct categories
      ! (should not be necessary unless restarting from a run with
      !  different category boundaries).
      !
      ! If called, this subroutine does not give exact restart.
      !-----------------------------------------------------------------
!!!      call cleanup_itd

      !-----------------------------------------------------------------
      ! compute aggregate ice state and open water area
      !-----------------------------------------------------------------

      !$OMP PARALLEL DO PRIVATE(iblk,i,j)
      do iblk = 1, nblocks

      do j = 1, ny_block
      do i = 1, nx_block
         if (tmask((j-1)*nx_block+i,iblk) .or. opmask((j-1)*nx_block+i,iblk)) &
            call icepack_aggregate(aicen = aicen(i,j,:,iblk),     &
                                   trcrn = trcrn(i,j,:,:,iblk),   &
                                   vicen = vicen(i,j,:,iblk),     &
                                   vsnon = vsnon(i,j,:,iblk),     &
                                   aice  = aice (i,j,  iblk),     &
                                   trcr  = trcr (i,j,:,iblk),     &
                                   vice  = vice (i,j,  iblk),     &
                                   vsno  = vsno (i,j,  iblk),     &
                                   aice0 = aice0(i,j,  iblk),     &
                                   trcr_depend   = trcr_depend,   &
                                   trcr_base     = trcr_base,     &
                                   n_trcr_strata = n_trcr_strata, &
                                   nt_strata     = nt_strata,     &
                                   Tf            = Tf(i,j,iblk))

         aice_init3d(i,j,iblk) = aice(i,j,iblk)
      enddo
      enddo

      enddo
      !$OMP END PARALLEL DO

      call icepack_warnings_flush(nu_diag)
      if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
         file=__FILE__, line=__LINE__)

      ! creates new file
      filename = trim(restart_dir) // '/iced.converted'
      call dumpfile(filename)
      call final_restart
      ! stop

      ! if runid is bering then need to correct npt for istep0
      if (trim(runid) == 'bering') then
         npt = npt - istep0
      endif

      end subroutine restartfile_v4

!=======================================================================

!=======================================================================
!  Direct insertion of ice concentration read from file.
!
!  Posey, et. al. 2015: Improving Arctic sea ice edge forecasts by
!  assimilating high horizontal resolution sea ice concentration
!  data into the US Navy's ice forecast systems.
!  The Cryosphere.  doi:10.5194/tc-9-1735-2015
!
!  Alan J. Wallcraft, COAPS/FSU, Nov 2024

      subroutine direct_adjust_aice(test)

        use ice_blocks, only: nx_block, ny_block
        use ice_domain, only: nblocks
        use ice_domain_size, only: nilyr, nslyr, ncat, max_blocks
        use ice_grid, only: tmask
        use ice_communicate, only: my_task, master_task
        use ice_constants, only: c0, c20, &
             p2, p1, p01, p001, &
             field_loc_center, &
             field_type_scalar
        use ice_fileunits, only: nu_diag
        use ice_flux, only:  &
             Tair, Tf, salinz, Tmltz, sst
        use ice_state, only:  &
             aice, aicen, vicen, vsnon, trcrn
        use ice_read_write, only: ice_check_nc, ice_read_nc, &
            ice_open_nc, ice_close_nc
        use ice_arrays_column, only: hin_max
        ! use icepack_mushy_physics, only: enthalpy_mush
        use icepack_intfc, only: icepack_init_trcr

        logical(kind=log_kind), optional, intent(in) :: &
             test         ! use internally generated aice

        ! --- local variables
        real(kind=dbl_kind) :: &
             q     ,    & ! scale factor
             aice_m,    & ! model aice
             aice_o,    & ! observation aice
             aice_t,    & ! target aice
             aice_i,    & ! insert ice
             Ti,        & ! target surface temperature
             edge_om,   & ! nominal ice edge zone
             diff_om,   & ! allowed model vs obs difference
             hin_om,    & ! new ice thickness
             aicen_old, & ! old value of aice to check when adding ice
             vsnon_old, & ! old value of snow volume to check when adding ice
             Tsfc         ! surface temp.
        integer (kind=int_kind) :: &
             fid          ! file id for netCDF file
        integer (kind=int_kind) :: &
             i, j, k, n, iblk ! counting  indices
        logical (kind=log_kind) :: &
             diag,      & ! diagnostic output
             ltest        ! local value of test argument
        real (kind=dbl_kind), dimension (nx_block,ny_block,max_blocks) :: &
             work1
        real (kind=dbl_kind), dimension(nilyr) :: &
             qin          ! ice enthalpy (J/m3)
        real (kind=dbl_kind), dimension(nslyr) :: &
             qsn          ! snow enthalpy (J/m3)
        character(len=char_len_long) :: &
             aice_filename, &! filename to read in
             aice_fldname    ! fieldname to read in

        ! parameters from icepack
        real (kind=dbl_kind) :: &
             puny, Tffresh, Tsmelt, Lfresh, cp_ice, cp_ocn, &
             rhos, rhoi
        integer (kind=int_kind) :: &
             nt_Tsfc, nt_sice, nt_qice, nt_qsno, &
             ktherm
        character(len=*), parameter :: subname = '(direct_adjust_aice)'

        diag = .true.
        ltest = .false.
        if (present(test)) then
           ltest = test
        endif
        aice_filename = trim(restart_dir)//'/sic.nc'
        aice_fldname = 'sic'

        ! get parameters from icepack
        call icepack_query_parameters( &
             puny_out=puny,            &
             Tffresh_out=Tffresh,      &
             Tsmelt_out=Tsmelt,        &
             Lfresh_out=Lfresh,        &
             cp_ice_out=cp_ice,        &
             cp_ocn_out=cp_ocn,        &
             rhos_out=rhos,            &
             rhoi_out=rhoi,            &
             ktherm_out=ktherm         )

        call icepack_query_tracer_indices( &
             nt_Tsfc_out=nt_Tsfc,          &
             nt_sice_out=nt_sice,          &
             nt_qice_out=nt_qice,          &
             nt_qsno_out=nt_qsno           )

        call icepack_warnings_flush(nu_diag)
        if (icepack_warnings_aborted()) call abort_ice(error_message=subname, &
             file=__FILE__, line=__LINE__)

        if (ltest) then
           if (my_task == master_task) then
              write(nu_diag,*) subname//" direct_adjust_aice rounding to nearest 1/20th"
           endif
           work1 = nint(aice*c20)/c20   ! round to nearest 5/100th
        else
           if (my_task == master_task) then
              write(nu_diag,*) subname//" direct_adjust_aice from "//trim(aice_filename)
           endif

           call ice_open_nc(trim(aice_filename), fid)
           call ice_read_nc(fid,1,trim(aice_fldname),work1,diag, &
                            field_loc=field_loc_center, &
                            field_type=field_type_scalar)
           call ice_close_nc(fid)
        endif

        edge_om = p2  ! nominal ice edge zone
        diff_om = p1  ! allowed model vs obs difference
        hin_om  = hin_max(1)*0.9_dbl_kind  !new ice thickness

        do iblk = 1, nblocks
           do j = 1, ny_block
           do i = 1, nx_block

              aice_o = work1(i,j,iblk) ! obs.  ice concentration
              aice_m = aice(i,j,iblk)  ! model ice concentration

              if     (.not.tmask((j-1)*nx_block+i,iblk)) then
                 ! land - do nothing
              elseif (aice_o.gt.p01 .and. &
                   abs(aice_o-aice_m).le.p01) then
                 ! model and obs are very close - do nothing
              elseif (min(aice_o,aice_m).ge.edge_om .and. &
                   abs(aice_o-aice_m).le.diff_om) then
                 ! model and obs are close enough - do nothing
              elseif (aice_o.eq.aice_m) then
              elseif (aice_o.lt.aice_m) then
                 if (aice_o.lt.p01)then
                    ! --- remove all ice ---
                    ! warm sst so the ice won't grow immediately
                    sst(i,j,iblk) = sst(i,j,iblk) + p2
                    do n=1,ncat
                       aicen(i,j,n,iblk) = c0
                       vicen(i,j,n,iblk) = c0
                       vsnon(i,j,n,iblk) = c0
                       call icepack_init_trcr( &
                            Tair     =   Tair(i,j,  iblk), &
                            Tf       =     Tf(i,j,  iblk), &
                            Sprofile = salinz(i,j,:,iblk), &
                            Tprofile =  Tmltz(i,j,:,iblk), &
                            Tsfc     = Tsfc,               &
                            qin      = qin(:),             &
                            qsn      = qsn(:)              )
                       ! surface temperature
                       trcrn(i,j,nt_Tsfc,n,iblk) = Tsfc ! deg C
                       ! ice enthalpy, salinity
                       do k = 1, nilyr
                          trcrn(i,j,nt_qice+k-1,n,iblk) = qin(k)
                          trcrn(i,j,nt_sice+k-1,n,iblk) = salinz(i,j,k,iblk)
                       enddo  ! nilyr
                       ! snow enthalpy
                       do k = 1, nslyr
                          trcrn(i,j,nt_qsno+k-1,n,iblk) = qsn(k)
                       enddo  ! nslyr
                    enddo !n
                 else !aice_o.ge.p01
                    if     (aice_o.lt.edge_om) then
                       ! --- target ice conc. is obs.
                       aice_t = aice_o
                    else !aice_m-aice_o.gt.diff_om
                       ! --- target ice conc. is obs.+diff_om
                       aice_t = aice_o + diff_om
                    endif
                    ! --- reduce ice to the target concentration,
                    !     completely exhasting ice categories in order ---
                    aice_i = aice_m - aice_t   !>=0.0
                    do n=1,ncat
                       if     (aice_i.le.p001) then
                          exit
                       elseif (aice_i.ge.aicen(i,j,n,iblk)) then
                          ! --- remove all of this category
                          aice_i = aice_i - aicen(i,j,n,iblk)
                          aicen(i,j,n,iblk) = c0
                          vicen(i,j,n,iblk) = c0
                          vsnon(i,j,n,iblk) = c0
                          call icepack_init_trcr( &
                               Tair     =   Tair(i,j,  iblk), &
                               Tf       =     Tf(i,j,  iblk), &
                               Sprofile = salinz(i,j,:,iblk), &
                               Tprofile =  Tmltz(i,j,:,iblk), &
                               Tsfc     = Tsfc,               &
                               qin      = qin(:),             &
                               qsn      = qsn(:)              )
                          ! surface temperature
                          trcrn(i,j,nt_Tsfc,n,iblk) = Tsfc ! deg C
                          ! ice enthalpy, salinity
                          do k = 1, nilyr
                             trcrn(i,j,nt_qice+k-1,n,iblk) = qin(k)
                             trcrn(i,j,nt_sice+k-1,n,iblk) = salinz(i,j,k,iblk)
                          enddo  ! nilyr
                          ! snow enthalpy
                          do k = 1, nslyr
                             trcrn(i,j,nt_qsno+k-1,n,iblk) = qsn(k)
                          enddo  ! nslyr
                       else  !aice_i.lt.aicen(i,j,n,iblk)
                          ! --- remove part of this category
                          q = (aicen(i,j,n,iblk) - aice_i) &
                               /aicen(i,j,n,iblk)              !<1
                          aice_i = c0

                          ! reduce aicen, vicen, vsnon by q
                          ! do not alter Tsfc since there is already
                          ! ice here.
                          aicen(i,j,n,iblk) = q*aicen(i,j,n,iblk)
                          vicen(i,j,n,iblk) = q*vicen(i,j,n,iblk)
                          vsnon(i,j,n,iblk) = q*vsnon(i,j,n,iblk)
                       endif    ! aice_i.gt.p001 and aice_i.lt.aicen
                    enddo       ! n
                 endif          ! aice_o.lt.p01
              elseif (aice_o.gt.p01) then  ! .and. aice_o.gt.aicen
                 if     (aice_m.lt.edge_om) then
                    ! --- target ice conc. is obs.
                    aice_t = aice_o
                 else !aice_o-aice_m.gt.diff_om
                    ! --- target ice conc. is obs.-diff_om
                    aice_t = aice_o - diff_om
                 endif
                 q = (aice_t-aice_m)
                 ! --- add ice to the target concentration,
                 ! --- with all new ice in category 1
                 ! --- cool sst so the ice won't melt immediately
                 sst(  i,j,  iblk) = sst(  i,j,  iblk) - q  ! 0 <= q <= 1
                 aicen_old         = aicen(i,j,1,iblk)  ! store to check for zero ice later
                 vsnon_old         = vsnon(i,j,1,iblk)  ! store to check for zero snow later
                 aicen(i,j,1,iblk) = aicen(i,j,1,iblk) + q
                 vicen(i,j,1,iblk) = vicen(i,j,1,iblk) + q*hin_om
                 vsnon(i,j,1,iblk) = vsnon(i,j,1,iblk) + q*hin_om*p2

                 ! ------------------------------------------------------
                 ! check for zero snow in 1st category.
                 ! It is possible that there was ice
                 ! but no snow. This would skip the loop below and an
                 ! error in snow thermo would occur. If snow was zero
                 ! specify enthalpy here
                 ! ------------------------------------------------------
                 if (vsnon_old < puny) then
                    do n=1,1           ! only do 1st category
                       ! --- snow layers
                       trcrn(i,j,nt_Tsfc,n,iblk) =   &      ! Tsfc
                            min(Tsmelt,Tair(i,j,iblk) - Tffresh)
                       Ti = min(c0,trcrn(i,j,nt_Tsfc,n,iblk))
                       do k=1,nslyr
                          trcrn(i,j,nt_qsno+k-1,n,iblk) = -rhos*(Lfresh - cp_ice*Ti)
                       enddo ! k
                    enddo ! n = 1,1
                 endif

                 ! ------------------------------------------------------
                 ! check for zero aice in 1st category.
                 ! if adding to an initially zero ice, we must define
                 ! qice, qsno, sice so thermo does not blow up.
                 ! ------------------------------------------------------
                 if (aicen_old < puny) then
                    do n =1,1  ! only do 1st category
                       call icepack_init_trcr( &
                            Tair     =   Tair(i,j,  iblk), &
                            Tf       =     Tf(i,j,  iblk), &
                            Sprofile = salinz(i,j,:,iblk), &
                            Tprofile =  Tmltz(i,j,:,iblk), &
                            Tsfc     = Tsfc,               &
                            qin      = qin(:),             &
                            qsn      = qsn(:)              )
                       ! surface temperature
                       trcrn(i,j,nt_Tsfc,n,iblk) = Tsfc ! deg C
                       ! ice enthalpy, salinity
                       do k = 1, nilyr
                          trcrn(i,j,nt_qice+k-1,n,iblk) = qin(k)
                          trcrn(i,j,nt_sice+k-1,n,iblk) = salinz(i,j,k,iblk)
                       enddo
                       ! snow enthalpy
                       do k = 1, nslyr
                          trcrn(i,j,nt_qsno+k-1,n,iblk) = qsn(k)
                       enddo               ! nslyr
                    enddo       ! n
                 endif          ! qice == c0
              endif             ! aice_o vs aice_m or tmask
           enddo                ! j
           enddo                ! i
        enddo                   ! iblk

      end subroutine direct_adjust_aice

!=======================================================================



      end module ice_restart_driver

!=======================================================================
