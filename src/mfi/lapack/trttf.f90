module mfi_lapack_trttf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TRTTF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trttf:strttf]], [[f77_trttf:dtrttf]], [[f77_trttf:ctrttf]], [[f77_trttf:ztrttf]].
interface mfi_trttf
    module procedure :: mfi_strttf
    module procedure :: mfi_dtrttf
    module procedure :: mfi_ctrttf
    module procedure :: mfi_ztrttf
end interface

contains

!> Modern interface for [[f77_trttf:f77_trttf]].
!> See also: [[mfi_trttf]], [[f77_trttf]].
!> Copies a triangular matrix (the `uplo` triangle of `a`, `n x n`) into
!> rectangular full packed (RFP) format in `arf` (at least `n(n+1)/2`
!> elements).
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_strttf(a, arf, transr, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: arf(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. int(n,int64)*(int(n,int64)+1)/2 > int(size(arf),int64)) then
        local_info = -1001
    else if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttf(local_transr, local_uplo, n, a, lda, arf, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trttf:f77_trttf]].
!> See also: [[mfi_trttf]], [[f77_trttf]].
!> Copies a triangular matrix (the `uplo` triangle of `a`, `n x n`) into
!> rectangular full packed (RFP) format in `arf` (at least `n(n+1)/2`
!> elements).
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_dtrttf(a, arf, transr, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: arf(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. int(n,int64)*(int(n,int64)+1)/2 > int(size(arf),int64)) then
        local_info = -1001
    else if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttf(local_transr, local_uplo, n, a, lda, arf, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trttf:f77_trttf]].
!> See also: [[mfi_trttf]], [[f77_trttf]].
!> Copies a triangular matrix (the `uplo` triangle of `a`, `n x n`) into
!> rectangular full packed (RFP) format in `arf` (at least `n(n+1)/2`
!> elements).
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_ctrttf(a, arf, transr, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(out) :: arf(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. int(n,int64)*(int(n,int64)+1)/2 > int(size(arf),int64)) then
        local_info = -1001
    else if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttf(local_transr, local_uplo, n, a, lda, arf, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trttf:f77_trttf]].
!> See also: [[mfi_trttf]], [[f77_trttf]].
!> Copies a triangular matrix (the `uplo` triangle of `a`, `n x n`) into
!> rectangular full packed (RFP) format in `arf` (at least `n(n+1)/2`
!> elements).
!>
!> `transr` (default `'N'`) selects normal (`'N'`) or transposed (`'T'`,
!> or `'C'` for the conjugate transpose of complex types) RFP storage,
!> `uplo` (default `'U'`) the triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_ztrttf(a, arf, transr, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(out) :: arf(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. int(n,int64)*(int(n,int64)+1)/2 > int(size(arf),int64)) then
        local_info = -1001
    else if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_trttf(local_transr, local_uplo, n, a, lda, arf, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trttf', local_info)
    end if
end subroutine
end module

