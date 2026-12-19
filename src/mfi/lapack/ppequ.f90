module mfi_lapack_ppequ
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PPEQU.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ppequ:sppequ]], [[f77_ppequ:dppequ]], [[f77_ppequ:cppequ]], [[f77_ppequ:zppequ]].
interface mfi_ppequ
    module procedure :: mfi_sppequ
    module procedure :: mfi_dppequ
    module procedure :: mfi_cppequ
    module procedure :: mfi_zppequ
end interface

contains

!> Modern interface for [[f77_ppequ:f77_ppequ]].
!> See also: [[mfi_ppequ]], [[f77_ppequ]].
!> Computes row and column scaling factors `s` that equilibrate a
!> symmetric/Hermitian positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements; `n` is derived from it, as in LAPACK95),
!> so that `diag(s) * a * diag(s)` has unit diagonal. `s` must have at
!> least `n` elements.
!>
!> `uplo` (default `'U'`) selects the packed triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_sppequ(ap, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppequ(local_uplo, n, ap, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppequ:f77_ppequ]].
!> See also: [[mfi_ppequ]], [[f77_ppequ]].
!> Computes row and column scaling factors `s` that equilibrate a
!> symmetric/Hermitian positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements; `n` is derived from it, as in LAPACK95),
!> so that `diag(s) * a * diag(s)` has unit diagonal. `s` must have at
!> least `n` elements.
!>
!> `uplo` (default `'U'`) selects the packed triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_dppequ(ap, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppequ(local_uplo, n, ap, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppequ:f77_ppequ]].
!> See also: [[mfi_ppequ]], [[f77_ppequ]].
!> Computes row and column scaling factors `s` that equilibrate a
!> symmetric/Hermitian positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements; `n` is derived from it, as in LAPACK95),
!> so that `diag(s) * a * diag(s)` has unit diagonal. `s` must have at
!> least `n` elements.
!>
!> `uplo` (default `'U'`) selects the packed triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_cppequ(ap, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppequ(local_uplo, n, ap, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppequ:f77_ppequ]].
!> See also: [[mfi_ppequ]], [[f77_ppequ]].
!> Computes row and column scaling factors `s` that equilibrate a
!> symmetric/Hermitian positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements; `n` is derived from it, as in LAPACK95),
!> so that `diag(s) * a * diag(s)` has unit diagonal. `s` must have at
!> least `n` elements.
!>
!> `uplo` (default `'U'`) selects the packed triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_zppequ(ap, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppequ(local_uplo, n, ap, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppequ', local_info)
    end if
end subroutine
end module

