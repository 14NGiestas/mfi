module mfi_lapack_lassq
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LASSQ.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lassq:slassq]], [[f77_lassq:dlassq]], [[f77_lassq:classq]], [[f77_lassq:zlassq]].
interface mfi_lassq
    module procedure :: mfi_slassq
    module procedure :: mfi_dlassq
    module procedure :: mfi_classq
    module procedure :: mfi_zlassq
end interface

contains

!> Modern interface for [[f77_lassq:f77_lassq]].
!> See also: [[mfi_lassq]], [[f77_lassq]].
!> Updates a sum of squares represented in scaled form:
!> `(scale**2)*sumsq := x(1)**2 + ... + x(n)**2 + (scale**2)*sumsq`.
!>
!> `scale` and `sumsq` are updated in place. `sumsq` is assumed non-negative.
pure subroutine mfi_slassq(x, scale, sumsq)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: x(:)
    real(REAL32), intent(inout) :: scale
    real(REAL32), intent(inout) :: sumsq
    integer :: n
    n = size(x)
    call f77_lassq(n, x, 1, scale, sumsq)
end subroutine
!> Modern interface for [[f77_lassq:f77_lassq]].
!> See also: [[mfi_lassq]], [[f77_lassq]].
!> Updates a sum of squares represented in scaled form:
!> `(scale**2)*sumsq := x(1)**2 + ... + x(n)**2 + (scale**2)*sumsq`.
!>
!> `scale` and `sumsq` are updated in place. `sumsq` is assumed non-negative.
pure subroutine mfi_dlassq(x, scale, sumsq)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: x(:)
    real(REAL64), intent(inout) :: scale
    real(REAL64), intent(inout) :: sumsq
    integer :: n
    n = size(x)
    call f77_lassq(n, x, 1, scale, sumsq)
end subroutine
!> Modern interface for [[f77_lassq:f77_lassq]].
!> See also: [[mfi_lassq]], [[f77_lassq]].
!> Updates a sum of squares represented in scaled form:
!> `(scale**2)*sumsq := x(1)**2 + ... + x(n)**2 + (scale**2)*sumsq`.
!>
!> `scale` and `sumsq` are updated in place. `sumsq` is assumed non-negative.
pure subroutine mfi_classq(x, scale, sumsq)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: x(:)
    real(REAL32), intent(inout) :: scale
    real(REAL32), intent(inout) :: sumsq
    integer :: n
    n = size(x)
    call f77_lassq(n, x, 1, scale, sumsq)
end subroutine
!> Modern interface for [[f77_lassq:f77_lassq]].
!> See also: [[mfi_lassq]], [[f77_lassq]].
!> Updates a sum of squares represented in scaled form:
!> `(scale**2)*sumsq := x(1)**2 + ... + x(n)**2 + (scale**2)*sumsq`.
!>
!> `scale` and `sumsq` are updated in place. `sumsq` is assumed non-negative.
pure subroutine mfi_zlassq(x, scale, sumsq)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: x(:)
    real(REAL64), intent(inout) :: scale
    real(REAL64), intent(inout) :: sumsq
    integer :: n
    n = size(x)
    call f77_lassq(n, x, 1, scale, sumsq)
end subroutine
end module

