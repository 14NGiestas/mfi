module mfi_lapack_laset
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LASET.
!> Supports s, d, c, z.
!> See also:
!> [[f77_laset:slaset]], [[f77_laset:dlaset]], [[f77_laset:claset]], [[f77_laset:zlaset]].
interface mfi_laset
    module procedure :: mfi_slaset
    module procedure :: mfi_dlaset
    module procedure :: mfi_claset
    module procedure :: mfi_zlaset
end interface

contains

!> Modern interface for [[f77_laset:f77_laset]].
!> See also: [[mfi_laset]], [[f77_laset]].
!> Initializes `a` (or only its upper `'U'` / lower `'L'` triangle) to
!> constants: `beta` on the diagonal and `alpha` elsewhere (`uplo='A'`,
!> the default, sets the whole matrix). `alpha`/`beta` default to 0 and 1.
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo`.
pure subroutine mfi_slaset(a, uplo, alpha, beta, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32), intent(in), optional :: alpha
    real(REAL32) :: local_alpha
    real(REAL32), intent(in), optional :: beta
    real(REAL32) :: local_beta
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (present(alpha)) then
        local_alpha = alpha
    else
        local_alpha = 0.0_wp
    end if
    if (present(beta)) then
        local_beta = beta
    else
        local_beta = 1.0_wp
    end if
    if (index('AaUuLl', local_uplo) == 0) then
        local_info = -1001
    else
        call f77_laset(local_uplo, m, n, local_alpha, local_beta, a, lda)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_laset', local_info)
    end if
end subroutine
!> Modern interface for [[f77_laset:f77_laset]].
!> See also: [[mfi_laset]], [[f77_laset]].
!> Initializes `a` (or only its upper `'U'` / lower `'L'` triangle) to
!> constants: `beta` on the diagonal and `alpha` elsewhere (`uplo='A'`,
!> the default, sets the whole matrix). `alpha`/`beta` default to 0 and 1.
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo`.
pure subroutine mfi_dlaset(a, uplo, alpha, beta, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64), intent(in), optional :: alpha
    real(REAL64) :: local_alpha
    real(REAL64), intent(in), optional :: beta
    real(REAL64) :: local_beta
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (present(alpha)) then
        local_alpha = alpha
    else
        local_alpha = 0.0_wp
    end if
    if (present(beta)) then
        local_beta = beta
    else
        local_beta = 1.0_wp
    end if
    if (index('AaUuLl', local_uplo) == 0) then
        local_info = -1001
    else
        call f77_laset(local_uplo, m, n, local_alpha, local_beta, a, lda)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_laset', local_info)
    end if
end subroutine
!> Modern interface for [[f77_laset:f77_laset]].
!> See also: [[mfi_laset]], [[f77_laset]].
!> Initializes `a` (or only its upper `'U'` / lower `'L'` triangle) to
!> constants: `beta` on the diagonal and `alpha` elsewhere (`uplo='A'`,
!> the default, sets the whole matrix). `alpha`/`beta` default to 0 and 1.
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo`.
pure subroutine mfi_claset(a, uplo, alpha, beta, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL32), intent(in), optional :: alpha
    complex(REAL32) :: local_alpha
    complex(REAL32), intent(in), optional :: beta
    complex(REAL32) :: local_beta
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (present(alpha)) then
        local_alpha = alpha
    else
        local_alpha = cmplx(0.0_wp, 0.0_wp, wp)
    end if
    if (present(beta)) then
        local_beta = beta
    else
        local_beta = cmplx(1.0_wp, 0.0_wp, wp)
    end if
    if (index('AaUuLl', local_uplo) == 0) then
        local_info = -1001
    else
        call f77_laset(local_uplo, m, n, local_alpha, local_beta, a, lda)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_laset', local_info)
    end if
end subroutine
!> Modern interface for [[f77_laset:f77_laset]].
!> See also: [[mfi_laset]], [[f77_laset]].
!> Initializes `a` (or only its upper `'U'` / lower `'L'` triangle) to
!> constants: `beta` on the diagonal and `alpha` elsewhere (`uplo='A'`,
!> the default, sets the whole matrix). `alpha`/`beta` default to 0 and 1.
!>
!> `info` is `0` on success and `-1001` for an invalid `uplo`.
pure subroutine mfi_zlaset(a, uplo, alpha, beta, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL64), intent(in), optional :: alpha
    complex(REAL64) :: local_alpha
    complex(REAL64), intent(in), optional :: beta
    complex(REAL64) :: local_beta
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'A'
    end if
    if (present(alpha)) then
        local_alpha = alpha
    else
        local_alpha = cmplx(0.0_wp, 0.0_wp, wp)
    end if
    if (present(beta)) then
        local_beta = beta
    else
        local_beta = cmplx(1.0_wp, 0.0_wp, wp)
    end if
    if (index('AaUuLl', local_uplo) == 0) then
        local_info = -1001
    else
        call f77_laset(local_uplo, m, n, local_alpha, local_beta, a, lda)
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_laset', local_info)
    end if
end subroutine
end module

