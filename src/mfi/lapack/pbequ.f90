module mfi_lapack_pbequ
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBEQU.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbequ:spbequ]], [[f77_pbequ:dpbequ]], [[f77_pbequ:cpbequ]], [[f77_pbequ:zpbequ]].
interface mfi_pbequ
    module procedure :: mfi_spbequ
    module procedure :: mfi_dpbequ
    module procedure :: mfi_cpbequ
    module procedure :: mfi_zpbequ
end interface

contains

!> Modern interface for [[f77_pbequ:f77_pbequ]].
!> See also: [[mfi_pbequ]], [[f77_pbequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite band matrix
!> stored with `kd+1` rows (`A(i,j)` at `ab(kd+1+i-j, j)` for `uplo='U'`
!> and `ab(1+i-j, j)` for `uplo='L'`), so that
!> `diag(s) * a * diag(s)` has unit diagonal. The half-bandwidth is
!> `size(ab,1)-1` and `n` is `size(ab,2)`.
!>
!> `uplo` (default `'U'`) selects the stored triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_spbequ(ab, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbequ(local_uplo, n, kd, ab, ldab, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbequ:f77_pbequ]].
!> See also: [[mfi_pbequ]], [[f77_pbequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite band matrix
!> stored with `kd+1` rows (`A(i,j)` at `ab(kd+1+i-j, j)` for `uplo='U'`
!> and `ab(1+i-j, j)` for `uplo='L'`), so that
!> `diag(s) * a * diag(s)` has unit diagonal. The half-bandwidth is
!> `size(ab,1)-1` and `n` is `size(ab,2)`.
!>
!> `uplo` (default `'U'`) selects the stored triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_dpbequ(ab, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbequ(local_uplo, n, kd, ab, ldab, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbequ:f77_pbequ]].
!> See also: [[mfi_pbequ]], [[f77_pbequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite band matrix
!> stored with `kd+1` rows (`A(i,j)` at `ab(kd+1+i-j, j)` for `uplo='U'`
!> and `ab(1+i-j, j)` for `uplo='L'`), so that
!> `diag(s) * a * diag(s)` has unit diagonal. The half-bandwidth is
!> `size(ab,1)-1` and `n` is `size(ab,2)`.
!>
!> `uplo` (default `'U'`) selects the stored triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_cpbequ(ab, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbequ(local_uplo, n, kd, ab, ldab, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbequ:f77_pbequ]].
!> See also: [[mfi_pbequ]], [[f77_pbequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite band matrix
!> stored with `kd+1` rows (`A(i,j)` at `ab(kd+1+i-j, j)` for `uplo='U'`
!> and `ab(1+i-j, j)` for `uplo='L'`), so that
!> `diag(s) * a * diag(s)` has unit diagonal. The half-bandwidth is
!> `size(ab,1)-1` and `n` is `size(ab,2)`.
!>
!> `uplo` (default `'U'`) selects the stored triangle. `scond` (smallest
!> over largest factor) and `amax` (largest element magnitude) are
!> optional diagnostics.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_zpbequ(ab, s, uplo, scond, amax, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbequ(local_uplo, n, kd, ab, ldab, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbequ', local_info)
    end if
end subroutine
end module

