module MethodCellSlabModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DONE, DEM9
  use MethodModule, only: MethodType, LEVEL_FEATURE, LEVEL_SUBFEATURE
  use MethodCellModule, only: MethodCellType
  use MethodCellPollockModule, only: MethodCellPollockType, &
                                     create_method_cell_pollock
  use MethodCellPollockQuadModule, only: MethodCellPollockQuadType, &
                                         create_method_cell_quad
  use MethodCellTernaryModule, only: MethodCellTernaryType, &
                                     create_method_cell_ternary
  use CellModule, only: CellType
  use CellPolyModule, only: CellPolyType, create_cell_poly
  use CellRectModule, only: CellRectType
  use CellRectQuadModule, only: CellRectQuadType
  use CellUtilModule, only: cell_poly_to_rect, cell_poly_to_quad
  use ParticleModule, only: ParticleType
  implicit none

  private
  public :: MethodCellSlabType
  public :: create_method_cell_slab
  public :: get_cut_flows

  !> @brief Tracking method for cells with sides divided in elevation.
  !!
  !! The cell is cut into horizontal slabs wherever a neighbor's part of a
  !! side begins or ends, so flow through each side of a slab is uniform.
  !! Each slab is tracked as a cell would be. Flow through a cut is uniform
  !! over the cut, and follows from mass balance.
  !!
  !! Cuts and slabs are numbered from the bottom. Slab i lies between cuts
  !! i - 1 and i. Cuts 0 and nslabs are the bottom and top of the cell.
  !<
  type, extends(MethodCellType) :: MethodCellSlabType
    private
    type(MethodCellPollockType), pointer :: method_cell_plck => null()
    type(MethodCellPollockQuadType), pointer :: method_cell_quad => null()
    type(MethodCellTernaryType), pointer :: method_cell_tern => null()
    type(CellPolyType), pointer :: slab => null() !< the current slab
    integer(I4B) :: nslabs !< number of slabs
    real(DP), allocatable :: zcut(:) !< elevation of each cut, as a fraction of cell height
    real(DP), allocatable :: qcut(:) !< upward flow through each cut
    real(DP), allocatable :: sideflow(:, :) !< flow into each slab (column) through each side (row)
  contains
    procedure, public :: apply => apply_mcs
    procedure, public :: deallocate => destroy_mcs
    procedure, public :: load => load_mcs
    procedure, public :: pass => pass_mcs
    procedure, public :: set_slabs
    procedure, private :: find_slab
    procedure, private :: get_cut_elevation
    procedure, private :: load_slab
  end type MethodCellSlabType

contains

  !> @brief Create a tracking method
  subroutine create_method_cell_slab(method)
    type(MethodCellSlabType), pointer :: method

    allocate (method)
    allocate (method%name)
    method%name = "slab"
    method%delegates = .true.
    call create_cell_poly(method%slab)
    call create_method_cell_pollock(method%method_cell_plck)
    call create_method_cell_quad(method%method_cell_quad)
    call create_method_cell_ternary(method%method_cell_tern)
    method%method_cell_plck%nested = .true.
    method%method_cell_quad%nested = .true.
    method%method_cell_tern%nested = .true.
  end subroutine create_method_cell_slab

  !> @brief Destroy the tracking method
  subroutine destroy_mcs(this)
    class(MethodCellSlabType), intent(inout) :: this

    deallocate (this%name)
    call this%slab%destroy()
    deallocate (this%slab)
    call this%method_cell_plck%deallocate()
    deallocate (this%method_cell_plck)
    call this%method_cell_quad%deallocate()
    deallocate (this%method_cell_quad)
    call this%method_cell_tern%deallocate()
    deallocate (this%method_cell_tern)
  end subroutine destroy_mcs

  !> @brief Set the slabs. Assumes the cell is already set.
  subroutine set_slabs(this, zcut, sideflow)
    ! dummy
    class(MethodCellSlabType), intent(inout) :: this
    real(DP), intent(in) :: zcut(0:) !< elevations of the cuts, as fractions of cell height
    real(DP), intent(in) :: sideflow(:, :) !< flow into each slab (column) through each side (row)

    this%nslabs = size(sideflow, 2)
    if (allocated(this%zcut)) deallocate (this%zcut, this%qcut)
    allocate (this%zcut(0:this%nslabs))
    allocate (this%qcut(0:this%nslabs))
    this%zcut = zcut
    this%sideflow = sideflow
    this%qcut = get_cut_flows(zcut, sum(sideflow, dim=1), &
                              this%cell%defn%get_botflow(), &
                              this%cell%defn%get_topflow())
  end subroutine set_slabs

  !> @brief Get the upward flow through each cut from mass balance.
  !!
  !! Water added to the cell other than through its faces, which is
  !! whatever balances the flow through them, is divided by volume.
  !<
  pure function get_cut_flows(zcut, qside, qbot, qtop) result(qcut)
    ! dummy
    real(DP), intent(in) :: zcut(0:) !< elevations of the cuts, as fractions of cell height
    real(DP), intent(in) :: qside(:) !< flow into each slab through its sides
    real(DP), intent(in) :: qbot !< flow into the cell through its bottom
    real(DP), intent(in) :: qtop !< flow into the cell through its top
    real(DP) :: qcut(0:size(qside))
    ! local
    integer(I4B) :: i, n
    real(DP) :: qdist

    n = size(qside)
    qdist = -(sum(qside) + qbot + qtop)
    qcut(0) = qbot
    do i = 1, n - 1
      qcut(i) = qcut(i - 1) + qside(i) + qdist * (zcut(i) - zcut(i - 1))
    end do
    qcut(n) = -qtop
  end function get_cut_flows

  !> @brief Track the particle through the cell, slab by slab
  subroutine apply_mcs(this, particle, tmax)
    ! dummy
    class(MethodCellSlabType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax

    call this%assess(particle, this%cell%defn, tmax)
    if (.not. particle%advancing) return

    this%islab = this%find_slab(particle)
    call this%track(particle, 2, tmax)
  end subroutine apply_mcs

  !> @brief Find the slab containing the particle.
  !!
  !! On a cut, this is the slab with inflow through the side by which the
  !! particle entered the cell. If that doesn't decide it, it's the slab
  !! toward which water flows through the cut.
  !<
  function find_slab(this, particle) result(islab)
    ! dummy
    class(MethodCellSlabType), intent(in) :: this
    type(ParticleType), intent(in) :: particle
    integer(I4B) :: islab
    ! local
    integer(I4B) :: i, m
    real(DP) :: z
    logical(LGP) :: up, inflow(2)

    associate (defn => this%cell%defn)
      z = (particle%z - defn%bot) / (defn%top - defn%bot)
      m = particle%iboundary(LEVEL_FEATURE)
      islab = 1
      do i = 1, this%nslabs - 1
        if (abs(z - this%zcut(i)) <= DEM9) then
          up = this%qcut(i) > DZERO
          if (m >= 1 .and. m <= defn%npolyverts) then
            inflow = this%sideflow(m, i:i + 1) > DZERO
            if (inflow(1) .neqv. inflow(2)) up = inflow(2)
          end if
        else
          up = z > this%zcut(i)
        end if
        if (up) islab = i + 1
      end do
    end associate
  end function find_slab

  !> @brief Get the elevation of a cut.
  function get_cut_elevation(this, icut) result(z)
    class(MethodCellSlabType), intent(in) :: this
    integer(I4B), intent(in) :: icut
    real(DP) :: z

    associate (defn => this%cell%defn)
      z = (DONE - this%zcut(icut)) * defn%bot + this%zcut(icut) * defn%top
    end associate
  end function get_cut_elevation

  !> @brief Load the current slab and the method for tracking through it
  subroutine load_mcs(this, particle, next_level, submethod)
    ! dummy
    class(MethodCellSlabType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer, intent(in) :: next_level
    class(MethodType), pointer, intent(inout) :: submethod
    ! local
    class(CellType), pointer :: base
    type(CellRectType), pointer :: rect
    type(CellRectQuadType), pointer :: quad
    integer(I4B) :: nsub

    ! choose the method as for a whole cell
    if (this%cell%defn%can_be_rect .and. .not. particle%frctrn) then
      nsub = 1
      submethod => this%method_cell_plck
    else if (this%cell%defn%can_be_quad .and. .not. particle%frctrn) then
      nsub = 4
      submethod => this%method_cell_quad
    else
      nsub = this%cell%defn%npolyverts
      submethod => this%method_cell_tern
    end if

    call this%load_slab(nsub)
    base => this%slab
    if (associated(submethod, this%method_cell_plck)) then
      call cell_poly_to_rect(this%slab, rect)
      base => rect
    else if (associated(submethod, this%method_cell_quad)) then
      call cell_poly_to_quad(this%slab, quad)
      base => quad
    end if
    call submethod%init( &
      fmi=this%fmi, &
      cell=base, &
      events=this%events, &
      tracktimes=this%tracktimes)
  end subroutine load_mcs

  !> @brief Load the current slab's definition from the cell's.
  subroutine load_slab(this, nsub)
    ! dummy
    class(MethodCellSlabType), intent(inout) :: this
    integer(I4B), intent(in) :: nsub !< number of subcells in each slab
    ! local
    integer(I4B) :: nv

    this%slab%defn = this%cell%defn
    associate (defn => this%slab%defn, i => this%islab)
      nv = defn%npolyverts
      defn%bot = this%get_cut_elevation(i - 1)
      defn%top = this%get_cut_elevation(i)
      defn%faceflow(1:nv) = this%sideflow(:, i)
      defn%faceflow(nv + 1) = defn%faceflow(1)
      defn%faceflow(nv + 2) = this%qcut(i - 1)
      defn%faceflow(nv + 3) = -this%qcut(i)
      defn%distflow = this%qcut(i) - this%qcut(i - 1) - &
                      sum(this%sideflow(:, i))
      defn%isubcell0 = (i - 1) * nsub
    end associate
  end subroutine load_slab

  !> @brief Pass the particle through a cut to the next slab, or to the
  !! cell face
  subroutine pass_mcs(this, particle)
    ! dummy
    class(MethodCellSlabType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: nv

    ! slabs and the cell number their faces alike
    nv = this%cell%defn%npolyverts
    if (particle%iboundary(LEVEL_FEATURE) == nv + 2 .and. &
        this%islab > 1) then
      particle%z = this%get_cut_elevation(this%islab - 1)
      this%islab = this%islab - 1
    else if (particle%iboundary(LEVEL_FEATURE) == nv + 3 .and. &
             this%islab < this%nslabs) then
      particle%z = this%get_cut_elevation(this%islab)
      this%islab = this%islab + 1
    else
      return
    end if
    particle%iboundary(LEVEL_FEATURE:) = 0
  end subroutine pass_mcs

end module MethodCellSlabModule
