module mfi_lapack_hpgst
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HPGST.
!> Supports c, z.
!> See also:
!> [[f77_hpgst:chpgst]], [[f77_hpgst:zhpgst]].
interface mfi_hpgst
    module procedure :: mfi_chpgst
    module procedure :: mfi_zhpgst
end interface

contains

!> Modern interface for [[f77_hpgst:f77_hpgst]].
!> See also: [[mfi_hpgst]], [[f77_hpgst]].
!> Reduces the symmetric/Hermitian positive-definite generalized
!> eigenproblem \( A x = \lambda B x \) to standard form, with `A` and the
!> Cholesky factor of `B` in packed storage (`n(n+1)/2` elements each, `n`
!> derived from `ap`, as in [[mfi_ppsv]]).
!>
!> `bp` must hold the Cholesky factor of the positive definite matrix `B`
!> (e.g. from [[mfi_pptrf]]). `itype` selects the problem: `1` for
!> \( A x = \lambda B x \), `2` for \( A B x = \lambda x \) and `3` for
!> \( B A x = \lambda x \). `ap` is overwritten by the transformed matrix;
!> `uplo` selects the packed triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `itype`/`uplo` or short `bp`).
pure subroutine mfi_chpgst(ap, bp, itype, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(in) :: bp(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    integer(int64) :: npack
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
    else if (size(bp) < npack) then
        local_info = -1001
    else
        call f77_hpgst(local_itype, local_uplo, n, ap, bp, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hpgst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hpgst:f77_hpgst]].
!> See also: [[mfi_hpgst]], [[f77_hpgst]].
!> Reduces the symmetric/Hermitian positive-definite generalized
!> eigenproblem \( A x = \lambda B x \) to standard form, with `A` and the
!> Cholesky factor of `B` in packed storage (`n(n+1)/2` elements each, `n`
!> derived from `ap`, as in [[mfi_ppsv]]).
!>
!> `bp` must hold the Cholesky factor of the positive definite matrix `B`
!> (e.g. from [[mfi_pptrf]]). `itype` selects the problem: `1` for
!> \( A x = \lambda B x \), `2` for \( A B x = \lambda x \) and `3` for
!> \( B A x = \lambda x \). `ap` is overwritten by the transformed matrix;
!> `uplo` selects the packed triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `itype`/`uplo` or short `bp`).
pure subroutine mfi_zhpgst(ap, bp, itype, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(in) :: bp(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
    integer(int64) :: npack
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
    else if (size(bp) < npack) then
        local_info = -1001
    else
        call f77_hpgst(local_itype, local_uplo, n, ap, bp, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hpgst', local_info)
    end if
end subroutine
end module

