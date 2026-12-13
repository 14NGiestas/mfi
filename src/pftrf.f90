module mfi_lapack_pftrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PFTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pftrf:spftrf]], [[f77_pftrf:dpftrf]], [[f77_pftrf:cpftrf]], [[f77_pftrf:zpftrf]].
interface mfi_pftrf
    module procedure :: mfi_spftrf
    module procedure :: mfi_dpftrf
    module procedure :: mfi_cpftrf
    module procedure :: mfi_zpftrf
end interface

contains

!> Modern interface for [[f77_pftrf:f77_pftrf]].
!> See also: [[mfi_pftrf]], [[f77_pftrf]].
!> Computes the Cholesky factorization of a positive definite matrix stored
!> in RFP format (`transr` selects `'N'`/`'T'` (or `'C'` for complex) storage
!> and `uplo` `'U'`/`'L'`, default `'N'`/`'U'`).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `transr`/`uplo`).
pure subroutine mfi_spftrf(a, transr, uplo, info)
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
    ! n(n+1)/2 <= apn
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
        call f77_pftrf(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info < 0) then
        call mfi_error('f77_pftrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftrf:f77_pftrf]].
!> See also: [[mfi_pftrf]], [[f77_pftrf]].
!> Computes the Cholesky factorization of a positive definite matrix stored
!> in RFP format (`transr` selects `'N'`/`'T'` (or `'C'` for complex) storage
!> and `uplo` `'U'`/`'L'`, default `'N'`/`'U'`).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `transr`/`uplo`).
pure subroutine mfi_dpftrf(a, transr, uplo, info)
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
    ! n(n+1)/2 <= apn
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
        call f77_pftrf(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info < 0) then
        call mfi_error('f77_pftrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftrf:f77_pftrf]].
!> See also: [[mfi_pftrf]], [[f77_pftrf]].
!> Computes the Cholesky factorization of a positive definite matrix stored
!> in RFP format (`transr` selects `'N'`/`'T'` (or `'C'` for complex) storage
!> and `uplo` `'U'`/`'L'`, default `'N'`/`'U'`).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `transr`/`uplo`).
pure subroutine mfi_cpftrf(a, transr, uplo, info)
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
    ! n(n+1)/2 <= apn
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
        call f77_pftrf(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info < 0) then
        call mfi_error('f77_pftrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pftrf:f77_pftrf]].
!> See also: [[mfi_pftrf]], [[f77_pftrf]].
!> Computes the Cholesky factorization of a positive definite matrix stored
!> in RFP format (`transr` selects `'N'`/`'T'` (or `'C'` for complex) storage
!> and `uplo` `'U'`/`'L'`, default `'N'`/`'U'`).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `transr`/`uplo`).
pure subroutine mfi_zpftrf(a, transr, uplo, info)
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
    ! n(n+1)/2 <= apn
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
        call f77_pftrf(local_transr, local_uplo, n, a, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info < 0) then
        call mfi_error('f77_pftrf', local_info)
    end if
end subroutine
end module

