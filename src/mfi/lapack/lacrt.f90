module mfi_lapack_lacrt
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LACRT.
!> Supports c, z.
!> See also:
!> [[f77_lacrt:clacrt]], [[f77_lacrt:zlacrt]].
interface mfi_lacrt
    module procedure :: mfi_clacrt
    module procedure :: mfi_zlacrt
end interface

contains

!> Modern interface for [[f77_lacrt:f77_lacrt]].
!> See also: [[mfi_lacrt]], [[f77_lacrt]].
!> Applies a plane rotation to two complex vectors:
!> `(cx, cy) := (c*cx + s*cy, c*cy - s*cx)`.
pure subroutine mfi_clacrt(cx, cy, c, s)
    complex(REAL32), intent(inout) :: cx(:)
    complex(REAL32), intent(inout) :: cy(:)
    complex(REAL32), intent(in) :: c
    complex(REAL32), intent(in) :: s
    integer :: n
    n = size(cx)
    if (n == 0) return
    if (size(cy) /= n) error stop "mfi_clacrt: invalid cy size"
    call f77_lacrt(n, cx, 1, cy, 1, c, s)
end subroutine
!> Modern interface for [[f77_lacrt:f77_lacrt]].
!> See also: [[mfi_lacrt]], [[f77_lacrt]].
!> Applies a plane rotation to two complex vectors:
!> `(cx, cy) := (c*cx + s*cy, c*cy - s*cx)`.
pure subroutine mfi_zlacrt(cx, cy, c, s)
    complex(REAL64), intent(inout) :: cx(:)
    complex(REAL64), intent(inout) :: cy(:)
    complex(REAL64), intent(in) :: c
    complex(REAL64), intent(in) :: s
    integer :: n
    n = size(cx)
    if (n == 0) return
    if (size(cy) /= n) error stop "mfi_zlacrt: invalid cy size"
    call f77_lacrt(n, cx, 1, cy, 1, c, s)
end subroutine
end module

