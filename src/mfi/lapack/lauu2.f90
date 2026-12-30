module mfi_lapack_lauu2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LAUU2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lauu2:slauu2]], [[f77_lauu2:dlauu2]], [[f77_lauu2:clauu2]], [[f77_lauu2:zlauu2]].
interface mfi_lauu2
    module procedure :: mfi_slauu2
    module procedure :: mfi_dlauu2
    module procedure :: mfi_clauu2
    module procedure :: mfi_zlauu2
end interface

contains

!> Modern interface for [[f77_lauu2:f77_lauu2]].
!> See also: [[mfi_lauu2]], [[f77_lauu2]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_slauu2(a, uplo, info)
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_lauu2(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauu2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lauu2:f77_lauu2]].
!> See also: [[mfi_lauu2]], [[f77_lauu2]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_dlauu2(a, uplo, info)
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_lauu2(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauu2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lauu2:f77_lauu2]].
!> See also: [[mfi_lauu2]], [[f77_lauu2]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_clauu2(a, uplo, info)
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_lauu2(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauu2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lauu2:f77_lauu2]].
!> See also: [[mfi_lauu2]], [[f77_lauu2]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_zlauu2(a, uplo, info)
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_lauu2(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauu2', local_info)
    end if
end subroutine
end module

