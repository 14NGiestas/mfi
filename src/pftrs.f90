module mfi_lapack_pftrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PFTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pftrs:spftrs]], [[f77_pftrs:dpftrs]], [[f77_pftrs:cpftrs]], [[f77_pftrs:zpftrs]].
interface mfi_pftrs
    module procedure :: mfi_spftrs
    module procedure :: mfi_dpftrs
    module procedure :: mfi_cpftrs
    module procedure :: mfi_zpftrs
end interface

contains

!> Modern interface for [[f77_pftrs:f77_pftrs]].
!> See also: [[mfi_pftrs]], [[f77_pftrs]].
!> Solves the positive definite system \( A X = B \) in RFP storage using
!> the factors from [[mfi_pftrf]] (`a`; `n` is derived from it).
!>
!> `transr`/`uplo` must match the factorization and default to `'N'`/`'U'`.
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short `b`).
pure subroutine mfi_spftrs(a, b, transr, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(a)
    ! Largest n with n(n+1)/2 <= size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(transr)) then
        local_transr = transr
    else
        local_transr = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftrs(local_transr, local_uplo, n, nrhs, a, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftrs:f77_pftrs]].
!> See also: [[mfi_pftrs]], [[f77_pftrs]].
!> Solves the positive definite system \( A X = B \) in RFP storage using
!> the factors from [[mfi_pftrf]] (`a`; `n` is derived from it).
!>
!> `transr`/`uplo` must match the factorization and default to `'N'`/`'U'`.
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short `b`).
pure subroutine mfi_dpftrs(a, b, transr, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(a)
    ! Largest n with n(n+1)/2 <= size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(transr)) then
        local_transr = transr
    else
        local_transr = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftrs(local_transr, local_uplo, n, nrhs, a, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftrs:f77_pftrs]].
!> See also: [[mfi_pftrs]], [[f77_pftrs]].
!> Solves the positive definite system \( A X = B \) in RFP storage using
!> the factors from [[mfi_pftrf]] (`a`; `n` is derived from it).
!>
!> `transr`/`uplo` must match the factorization and default to `'N'`/`'U'`.
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short `b`).
pure subroutine mfi_cpftrs(a, b, transr, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(a)
    ! Largest n with n(n+1)/2 <= size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(transr)) then
        local_transr = transr
    else
        local_transr = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftrs(local_transr, local_uplo, n, nrhs, a, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftrs:f77_pftrs]].
!> See also: [[mfi_pftrs]], [[f77_pftrs]].
!> Solves the positive definite system \( A X = B \) in RFP storage using
!> the factors from [[mfi_pftrf]] (`a`; `n` is derived from it).
!>
!> `transr`/`uplo` must match the factorization and default to `'N'`/`'U'`.
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short `b`).
pure subroutine mfi_zpftrs(a, b, transr, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(a)
    ! Largest n with n(n+1)/2 <= size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(transr)) then
        local_transr = transr
    else
        local_transr = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftrs(local_transr, local_uplo, n, nrhs, a, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftrs', local_info)
    end if
end subroutine
end module

