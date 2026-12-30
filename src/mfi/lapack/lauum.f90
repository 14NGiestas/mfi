module mfi_lapack_lauum
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LAUUM.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lauum:slauum]], [[f77_lauum:dlauum]], [[f77_lauum:clauum]], [[f77_lauum:zlauum]].
interface mfi_lauum
    module procedure :: mfi_slauum
    module procedure :: mfi_dlauum
    module procedure :: mfi_clauum
    module procedure :: mfi_zlauum
end interface

contains

!> Modern interface for [[f77_lauum:f77_lauum]].
!> See also: [[mfi_lauum]], [[f77_lauum]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_slauum(a, uplo, info)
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
        call f77_lauum(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauum', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lauum:f77_lauum]].
!> See also: [[mfi_lauum]], [[f77_lauum]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_dlauum(a, uplo, info)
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
        call f77_lauum(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauum', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lauum:f77_lauum]].
!> See also: [[mfi_lauum]], [[f77_lauum]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_clauum(a, uplo, info)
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
        call f77_lauum(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauum', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lauum:f77_lauum]].
!> See also: [[mfi_lauum]], [[f77_lauum]].
!> Computes the product `U * U^H` (`uplo='U'`, default) or `L^H * L`
!> (`uplo='L'`), where the triangular factor is stored in `a`.
pure subroutine mfi_zlauum(a, uplo, info)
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
        call f77_lauum(local_uplo, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lauum', local_info)
    end if
end subroutine
end module

