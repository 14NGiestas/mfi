module mfi_lapack_laswp
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LASWP.
!> Supports s, d, c, z.
!> See also:
!> [[f77_laswp:slaswp]], [[f77_laswp:dlaswp]], [[f77_laswp:claswp]], [[f77_laswp:zlaswp]].
interface mfi_laswp
    module procedure :: mfi_slaswp
    module procedure :: mfi_dlaswp
    module procedure :: mfi_claswp
    module procedure :: mfi_zlaswp
end interface

contains

!> Modern interface for [[f77_laswp:f77_laswp]].
!> See also: [[mfi_laswp]], [[f77_laswp]].
!> Applies the row interchanges `ipiv(k1:k2)` to the matrix `a` (as
!> returned by `?getrf`). `incx` (default 1) is the stride over `ipiv`:
!> for `incx > 1` the pivots used are `ipiv(k1 + (k-k1)*incx)`. A negative
!> `incx` is accepted by LAPACK but requires `ipiv` to be shifted so that
!> the indexed positions stay in bounds. Invalid input (`incx=0`, `k1 >
!> k2`, or an `ipiv` too short for the range) is ignored.
pure subroutine mfi_slaswp(a, ipiv, k1, k2, incx)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in), optional :: incx
    integer :: local_incx
    integer :: n, m, lda
    n = size(a,2)
    m = size(a,1)
    lda = max(1,m)
    if (present(incx)) then
        local_incx = incx
    else
        local_incx = 1
    end if
    if (local_incx == 0) return
    if (size(ipiv) < k1 + max(0,k2-k1)*abs(local_incx)) return
    call f77_laswp(n, a, lda, k1, k2, ipiv, local_incx)
end subroutine
!> Modern interface for [[f77_laswp:f77_laswp]].
!> See also: [[mfi_laswp]], [[f77_laswp]].
!> Applies the row interchanges `ipiv(k1:k2)` to the matrix `a` (as
!> returned by `?getrf`). `incx` (default 1) is the stride over `ipiv`:
!> for `incx > 1` the pivots used are `ipiv(k1 + (k-k1)*incx)`. A negative
!> `incx` is accepted by LAPACK but requires `ipiv` to be shifted so that
!> the indexed positions stay in bounds. Invalid input (`incx=0`, `k1 >
!> k2`, or an `ipiv` too short for the range) is ignored.
pure subroutine mfi_dlaswp(a, ipiv, k1, k2, incx)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in), optional :: incx
    integer :: local_incx
    integer :: n, m, lda
    n = size(a,2)
    m = size(a,1)
    lda = max(1,m)
    if (present(incx)) then
        local_incx = incx
    else
        local_incx = 1
    end if
    if (local_incx == 0) return
    if (size(ipiv) < k1 + max(0,k2-k1)*abs(local_incx)) return
    call f77_laswp(n, a, lda, k1, k2, ipiv, local_incx)
end subroutine
!> Modern interface for [[f77_laswp:f77_laswp]].
!> See also: [[mfi_laswp]], [[f77_laswp]].
!> Applies the row interchanges `ipiv(k1:k2)` to the matrix `a` (as
!> returned by `?getrf`). `incx` (default 1) is the stride over `ipiv`:
!> for `incx > 1` the pivots used are `ipiv(k1 + (k-k1)*incx)`. A negative
!> `incx` is accepted by LAPACK but requires `ipiv` to be shifted so that
!> the indexed positions stay in bounds. Invalid input (`incx=0`, `k1 >
!> k2`, or an `ipiv` too short for the range) is ignored.
pure subroutine mfi_claswp(a, ipiv, k1, k2, incx)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in), optional :: incx
    integer :: local_incx
    integer :: n, m, lda
    n = size(a,2)
    m = size(a,1)
    lda = max(1,m)
    if (present(incx)) then
        local_incx = incx
    else
        local_incx = 1
    end if
    if (local_incx == 0) return
    if (size(ipiv) < k1 + max(0,k2-k1)*abs(local_incx)) return
    call f77_laswp(n, a, lda, k1, k2, ipiv, local_incx)
end subroutine
!> Modern interface for [[f77_laswp:f77_laswp]].
!> See also: [[mfi_laswp]], [[f77_laswp]].
!> Applies the row interchanges `ipiv(k1:k2)` to the matrix `a` (as
!> returned by `?getrf`). `incx` (default 1) is the stride over `ipiv`:
!> for `incx > 1` the pivots used are `ipiv(k1 + (k-k1)*incx)`. A negative
!> `incx` is accepted by LAPACK but requires `ipiv` to be shifted so that
!> the indexed positions stay in bounds. Invalid input (`incx=0`, `k1 >
!> k2`, or an `ipiv` too short for the range) is ignored.
pure subroutine mfi_zlaswp(a, ipiv, k1, k2, incx)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in), optional :: incx
    integer :: local_incx
    integer :: n, m, lda
    n = size(a,2)
    m = size(a,1)
    lda = max(1,m)
    if (present(incx)) then
        local_incx = incx
    else
        local_incx = 1
    end if
    if (local_incx == 0) return
    if (size(ipiv) < k1 + max(0,k2-k1)*abs(local_incx)) return
    call f77_laswp(n, a, lda, k1, k2, ipiv, local_incx)
end subroutine
end module

