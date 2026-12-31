module mfi_lapack_laruv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARUV.
!> Supports s, d.
!> See also:
!> [[f77_laruv:slaruv]], [[f77_laruv:dlaruv]].
interface mfi_laruv
    module procedure :: mfi_slaruv
    module procedure :: mfi_dlaruv
end interface

contains

!> Modern interface for [[f77_laruv:f77_laruv]].
!> See also: [[mfi_laruv]], [[f77_laruv]].
!> Returns a vector of random real numbers from a uniform (0,1) distribution.
!> `iseed` is the 4-element integer seed (modified in place; elements in
!> 0..4095 and `iseed(4)` must be odd). LAPACK requires `size(x) <= 128`.
pure subroutine mfi_slaruv(iseed, x)
    integer, intent(inout) :: iseed(4)
    real(REAL32), intent(out) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_laruv(iseed, n, x)
end subroutine
!> Modern interface for [[f77_laruv:f77_laruv]].
!> See also: [[mfi_laruv]], [[f77_laruv]].
!> Returns a vector of random real numbers from a uniform (0,1) distribution.
!> `iseed` is the 4-element integer seed (modified in place; elements in
!> 0..4095 and `iseed(4)` must be odd). LAPACK requires `size(x) <= 128`.
pure subroutine mfi_dlaruv(iseed, x)
    integer, intent(inout) :: iseed(4)
    real(REAL64), intent(out) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_laruv(iseed, n, x)
end subroutine
end module

