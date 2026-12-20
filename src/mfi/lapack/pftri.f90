module mfi_lapack_pftri
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PFTRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pftri:spftri]], [[f77_pftri:dpftri]], [[f77_pftri:cpftri]], [[f77_pftri:zpftri]].
interface mfi_pftri
    module procedure :: mfi_spftri
    module procedure :: mfi_dpftri
    module procedure :: mfi_cpftri
    module procedure :: mfi_zpftri
end interface

contains

!> Modern interface for [[f77_pftri:f77_pftri]].
!> See also: [[mfi_pftri]], [[f77_pftri]].
!> Computes the inverse of a positive definite matrix stored in
!> rectangular full packed (RFP) form (`n(n+1)/2` elements; `n` is derived
!> from `size(a)`, as in LAPACK95), typically after a Cholesky
!> factorization.
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the packed triangle.
!>
!> `info` follows the LAPACK convention (`> 0`: the factor is singular);
!> MFI's own error is `-1001` (invalid storage selector).
pure subroutine mfi_spftri(a, transr, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    apn = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftri(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftri:f77_pftri]].
!> See also: [[mfi_pftri]], [[f77_pftri]].
!> Computes the inverse of a positive definite matrix stored in
!> rectangular full packed (RFP) form (`n(n+1)/2` elements; `n` is derived
!> from `size(a)`, as in LAPACK95), typically after a Cholesky
!> factorization.
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the packed triangle.
!>
!> `info` follows the LAPACK convention (`> 0`: the factor is singular);
!> MFI's own error is `-1001` (invalid storage selector).
pure subroutine mfi_dpftri(a, transr, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    apn = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftri(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftri:f77_pftri]].
!> See also: [[mfi_pftri]], [[f77_pftri]].
!> Computes the inverse of a positive definite matrix stored in
!> rectangular full packed (RFP) form (`n(n+1)/2` elements; `n` is derived
!> from `size(a)`, as in LAPACK95), typically after a Cholesky
!> factorization.
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the packed triangle.
!>
!> `info` follows the LAPACK convention (`> 0`: the factor is singular);
!> MFI's own error is `-1001` (invalid storage selector).
pure subroutine mfi_cpftri(a, transr, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    apn = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftri(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftri:f77_pftri]].
!> See also: [[mfi_pftri]], [[f77_pftri]].
!> Computes the inverse of a positive definite matrix stored in
!> rectangular full packed (RFP) form (`n(n+1)/2` elements; `n` is derived
!> from `size(a)`, as in LAPACK95), typically after a Cholesky
!> factorization.
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the packed triangle.
!>
!> `info` follows the LAPACK convention (`> 0`: the factor is singular);
!> MFI's own error is `-1001` (invalid storage selector).
pure subroutine mfi_zpftri(a, transr, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    apn = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
    else if (n == 0) then
        local_info = 0
    else
        call f77_pftri(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pftri', local_info)
    end if
end subroutine
end module

