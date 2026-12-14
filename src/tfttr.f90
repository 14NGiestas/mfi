module mfi_lapack_tfttr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TFTTR.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tfttr:stfttr]], [[f77_tfttr:dtfttr]], [[f77_tfttr:ctfttr]], [[f77_tfttr:ztfttr]].
interface mfi_tfttr
    module procedure :: mfi_stfttr
    module procedure :: mfi_dtfttr
    module procedure :: mfi_ctfttr
    module procedure :: mfi_ztfttr
end interface

contains

!> Modern interface for [[f77_tfttr:f77_tfttr]].
!> See also: [[mfi_tfttr]], [[f77_tfttr]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_stfttr(arf, a, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: arf(:)
    real(REAL32), intent(out) :: a(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn, lda
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
        n = n + 1
    end do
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
    if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttr(local_transr, local_uplo, n, arf, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tfttr:f77_tfttr]].
!> See also: [[mfi_tfttr]], [[f77_tfttr]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_dtfttr(arf, a, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: arf(:)
    real(REAL64), intent(out) :: a(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn, lda
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
        n = n + 1
    end do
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
    if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttr(local_transr, local_uplo, n, arf, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tfttr:f77_tfttr]].
!> See also: [[mfi_tfttr]], [[f77_tfttr]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_ctfttr(arf, a, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: arf(:)
    complex(REAL32), intent(out) :: a(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn, lda
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
        n = n + 1
    end do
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
    if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttr(local_transr, local_uplo, n, arf, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tfttr:f77_tfttr]].
!> See also: [[mfi_tfttr]], [[f77_tfttr]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_ztfttr(arf, a, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: arf(:)
    complex(REAL64), intent(out) :: a(:,:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn, lda
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
        n = n + 1
    end do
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
    if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttr(local_transr, local_uplo, n, arf, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttr', local_info)
    end if
end subroutine
end module

