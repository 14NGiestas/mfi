module mfi_lapack_tftri
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TFTRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tftri:stftri]], [[f77_tftri:dtftri]], [[f77_tftri:ctftri]], [[f77_tftri:ztftri]].
interface mfi_tftri
    module procedure :: mfi_stftri
    module procedure :: mfi_dtftri
    module procedure :: mfi_ctftri
    module procedure :: mfi_ztftri
end interface

contains

!> Modern interface for [[f77_tftri:f77_tftri]].
!> See also: [[mfi_tftri]], [[f77_tftri]].
!> Computes the inverse of a triangular matrix stored in RFP format
!> (`a`, `n(n+1)/2` elements; `n` is derived from it). `transr`, `uplo` and
!> `diag` default to `'N'`, `'U'` and `'N'`.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector).
pure subroutine mfi_stftri(a, transr, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, an
    an = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(an, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(an,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(an,int64))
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
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0 .or. index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tftri(local_transr, local_uplo, local_diag, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tftri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tftri:f77_tftri]].
!> See also: [[mfi_tftri]], [[f77_tftri]].
!> Computes the inverse of a triangular matrix stored in RFP format
!> (`a`, `n(n+1)/2` elements; `n` is derived from it). `transr`, `uplo` and
!> `diag` default to `'N'`, `'U'` and `'N'`.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector).
pure subroutine mfi_dtftri(a, transr, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, an
    an = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(an, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(an,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(an,int64))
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
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('NnTt', local_transr) == 0 .or. index('UuLl', local_uplo) == 0 .or. index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tftri(local_transr, local_uplo, local_diag, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tftri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tftri:f77_tftri]].
!> See also: [[mfi_tftri]], [[f77_tftri]].
!> Computes the inverse of a triangular matrix stored in RFP format
!> (`a`, `n(n+1)/2` elements; `n` is derived from it). `transr`, `uplo` and
!> `diag` default to `'N'`, `'U'` and `'N'`.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector).
pure subroutine mfi_ctftri(a, transr, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, an
    an = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(an, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(an,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(an,int64))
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
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0 .or. index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tftri(local_transr, local_uplo, local_diag, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tftri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tftri:f77_tftri]].
!> See also: [[mfi_tftri]], [[f77_tftri]].
!> Computes the inverse of a triangular matrix stored in RFP format
!> (`a`, `n(n+1)/2` elements; `n` is derived from it). `transr`, `uplo` and
!> `diag` default to `'N'`, `'U'` and `'N'`.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector).
pure subroutine mfi_ztftri(a, transr, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, an
    an = size(a)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(an, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(an,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(an,int64))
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
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('NnCc', local_transr) == 0 .or. index('UuLl', local_uplo) == 0 .or. index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tftri(local_transr, local_uplo, local_diag, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tftri', local_info)
    end if
end subroutine
end module

