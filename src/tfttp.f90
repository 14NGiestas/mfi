module mfi_lapack_tfttp
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TFTTP.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tfttp:stfttp]], [[f77_tfttp:dtfttp]], [[f77_tfttp:ctfttp]], [[f77_tfttp:ztfttp]].
interface mfi_tfttp
    module procedure :: mfi_stfttp
    module procedure :: mfi_dtfttp
    module procedure :: mfi_ctfttp
    module procedure :: mfi_ztfttp
end interface

contains

!> Modern interface for [[f77_tfttp:f77_tfttp]].
!> See also: [[mfi_tfttp]], [[f77_tfttp]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to packed storage (`ap`).
pure subroutine mfi_stfttp(arf, ap, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: arf(:)
    real(REAL32), intent(out) :: ap(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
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
    else if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttp(local_transr, local_uplo, n, arf, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttp', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tfttp:f77_tfttp]].
!> See also: [[mfi_tfttp]], [[f77_tfttp]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to packed storage (`ap`).
pure subroutine mfi_dtfttp(arf, ap, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: arf(:)
    real(REAL64), intent(out) :: ap(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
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
    else if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttp(local_transr, local_uplo, n, arf, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttp', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tfttp:f77_tfttp]].
!> See also: [[mfi_tfttp]], [[f77_tfttp]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to packed storage (`ap`).
pure subroutine mfi_ctfttp(arf, ap, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: arf(:)
    complex(REAL32), intent(out) :: ap(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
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
    else if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttp(local_transr, local_uplo, n, arf, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttp', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tfttp:f77_tfttp]].
!> See also: [[mfi_tfttp]], [[f77_tfttp]].
!> Converts a triangular matrix from RFP storage (`arf`, `n(n+1)/2`
!> elements; `n` is derived from it) to packed storage (`ap`).
pure subroutine mfi_ztfttp(arf, ap, transr, uplo, info)
!> `transr` defaults to `'N'` and `uplo` to `'U'`.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid selector or short output).
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: arf(:)
    complex(REAL64), intent(out) :: ap(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, arfn
    arfn = size(arf)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(arfn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(arfn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(arfn,int64))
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
    else if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tfttp(local_transr, local_uplo, n, arf, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tfttp', local_info)
    end if
end subroutine
end module

