module mfi_lapack_lacgv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LACGV.
!> Supports c, z.
!> See also:
!> [[f77_lacgv:clacgv]], [[f77_lacgv:zlacgv]].
interface mfi_lacgv
    module procedure :: mfi_clacgv
    module procedure :: mfi_zlacgv
end interface

contains

!> Modern interface for [[f77_lacgv:f77_lacgv]].
!> See also: [[mfi_lacgv]], [[f77_lacgv]].
!> Conjugates a complex vector in place.
pure subroutine mfi_clacgv(x)
    complex(REAL32), intent(inout) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_lacgv(n, x, 1)
end subroutine
!> Modern interface for [[f77_lacgv:f77_lacgv]].
!> See also: [[mfi_lacgv]], [[f77_lacgv]].
!> Conjugates a complex vector in place.
pure subroutine mfi_zlacgv(x)
    complex(REAL64), intent(inout) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_lacgv(n, x, 1)
end subroutine
end module

