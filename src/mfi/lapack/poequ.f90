module mfi_lapack_poequ
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for POEQU.
!> Supports s, d, c, z.
!> See also:
!> [[f77_poequ:spoequ]], [[f77_poequ:dpoequ]], [[f77_poequ:cpoequ]], [[f77_poequ:zpoequ]].
interface mfi_poequ
    module procedure :: mfi_spoequ
    module procedure :: mfi_dpoequ
    module procedure :: mfi_cpoequ
    module procedure :: mfi_zpoequ
end interface

contains

!> Modern interface for [[f77_poequ:f77_poequ]].
!> See also: [[mfi_poequ]], [[f77_poequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite matrix so that
!> `diag(s) * a * diag(s)` has unit diagonal. `scond` (smallest over
!> largest factor) and `amax` (largest element magnitude) are optional
!> diagnostics: a small `scond` or an extreme `amax` means the matrix is
!> badly scaled.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_spoequ(a, s, scond, amax, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (size(a,1) < n .or. size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_poequ(n, a, lda, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_poequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_poequ:f77_poequ]].
!> See also: [[mfi_poequ]], [[f77_poequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite matrix so that
!> `diag(s) * a * diag(s)` has unit diagonal. `scond` (smallest over
!> largest factor) and `amax` (largest element magnitude) are optional
!> diagnostics: a small `scond` or an extreme `amax` means the matrix is
!> badly scaled.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_dpoequ(a, s, scond, amax, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (size(a,1) < n .or. size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_poequ(n, a, lda, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_poequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_poequ:f77_poequ]].
!> See also: [[mfi_poequ]], [[f77_poequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite matrix so that
!> `diag(s) * a * diag(s)` has unit diagonal. `scond` (smallest over
!> largest factor) and `amax` (largest element magnitude) are optional
!> diagnostics: a small `scond` or an extreme `amax` means the matrix is
!> badly scaled.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_cpoequ(a, s, scond, amax, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (size(a,1) < n .or. size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_poequ(n, a, lda, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_poequ', local_info)
    end if
end subroutine
!> Modern interface for [[f77_poequ:f77_poequ]].
!> See also: [[mfi_poequ]], [[f77_poequ]].
!> Computes row and column scaling factors `s` (at least `n`) that
!> equilibrate a symmetric/Hermitian positive definite matrix so that
!> `diag(s) * a * diag(s)` has unit diagonal. `scond` (smallest over
!> largest factor) and `amax` (largest element magnitude) are optional
!> diagnostics: a small `scond` or an extreme `amax` means the matrix is
!> badly scaled.
!>
!> `info` follows the LAPACK convention (`> 0`: `a(i,i)` is not
!> positive); MFI's own errors are `-1001` (invalid wrapper argument).
pure subroutine mfi_zpoequ(a, s, scond, amax, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    real(wp), intent(out), optional :: scond
    real(wp) :: local_scond
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    local_scond = 1.0_wp
    local_amax = 0.0_wp
    if (size(a,1) < n .or. size(s) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_poequ(n, a, lda, s, local_scond, local_amax, local_info)
    end if
    if (present(scond)) scond = local_scond
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_poequ', local_info)
    end if
end subroutine
end module

