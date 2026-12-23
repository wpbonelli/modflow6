module TestMethodCellSlab
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DONE
  use testdrive, only: check, error_type, new_unittest, unittest_type
  use MathUtilModule, only: is_close
  use MethodCellSlabModule, only: get_cut_flows
  implicit none
  private
  public :: collect_methodcellslab

contains

  subroutine collect_methodcellslab(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("no_effect", test_no_effect), &
                new_unittest("uneven", test_uneven), &
                new_unittest("both_ways", test_both_ways) &
                ]
  end subroutine collect_methodcellslab

  !> @brief If flow through the sides is even, vertical flow varies
  !! linearly with height, as in a cell that is not cut.
  subroutine test_no_effect(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: zcut(0:3), qcut(0:3), qside
    real(DP), parameter :: qbot = 3.0_DP, qtop = -7.0_DP
    integer(I4B) :: i

    zcut = (/DZERO, 0.1_DP, 0.7_DP, DONE/)
    qside = 2.5_DP
    qcut = get_cut_flows(zcut, qside * (zcut(1:3) - zcut(0:2)), qbot, qtop)
    do i = 0, 3
      call check(error, is_close(qcut(i), qbot + zcut(i) * (-qtop - qbot)))
      if (allocated(error)) return
    end do
  end subroutine test_no_effect

  !> @brief Water added in the cell is divided by volume, and every
  !! slab balances.
  subroutine test_uneven(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: zcut(0:2), qcut(0:2), qside(2)

    ! sides and ends take 10, so 10 is added, 2 of it in the lower slab
    zcut = (/DZERO, 0.2_DP, DONE/)
    qside = (/-6.0_DP, -1.0_DP/)
    qcut = get_cut_flows(zcut, qside, -1.0_DP, -2.0_DP)
    call check(error, is_close(qcut(0), -1.0_DP))
    if (allocated(error)) return
    call check(error, is_close(qcut(1), -5.0_DP))
    if (allocated(error)) return
    call check(error, is_close(qcut(2), 2.0_DP))
    if (allocated(error)) return
    call check(error, is_close(qcut(1) + qside(2) + 8.0_DP, qcut(2)))
  end subroutine test_uneven

  !> @brief Water that enters one slab and leaves another passes
  !! through the cuts between them.
  subroutine test_both_ways(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: zcut(0:3), qcut(0:3)

    zcut = (/DZERO, 0.25_DP, 0.5_DP, DONE/)
    qcut = get_cut_flows(zcut, (/5.0_DP, DZERO, -5.0_DP/), DZERO, DZERO)
    call check(error, all(qcut == (/DZERO, 5.0_DP, 5.0_DP, DZERO/)))
  end subroutine test_both_ways

end module TestMethodCellSlab
