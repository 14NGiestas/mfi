module mfi_lapack_potrf2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for POTRF2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_potrf2:spotrf2]], [[f77_potrf2:dpotrf2]], [[f77_potrf2:cpotrf2]], [[f77_potrf2:zpotrf2]].
interface mfi_potrf2
    module procedure :: mfi_spotrf2
    module procedure :: mfi_dpotrf2
    module procedure :: mfi_cpotrf2
    module procedure :: mfi_zpotrf2
end interface

contains

!> Modern interface for [[f77_potrf2:f77_potrf2]].
!> See also: [[mfi_potrf2]], [[f77_potrf2]].
pure subroutine mfi_spotrf2(a, uplo, info)
    integer, parameter :: wp = REAL32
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
    call f77_potrf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrf2:f77_potrf2]].
!> See also: [[mfi_potrf2]], [[f77_potrf2]].
pure subroutine mfi_dpotrf2(a, uplo, info)
    integer, parameter :: wp = REAL64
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
    call f77_potrf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrf2:f77_potrf2]].
!> See also: [[mfi_potrf2]], [[f77_potrf2]].
pure subroutine mfi_cpotrf2(a, uplo, info)
    integer, parameter :: wp = REAL32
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
    call f77_potrf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrf2:f77_potrf2]].
!> See also: [[mfi_potrf2]], [[f77_potrf2]].
pure subroutine mfi_zpotrf2(a, uplo, info)
    integer, parameter :: wp = REAL64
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
    call f77_potrf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf2', local_info)
    end if
end subroutine
end module

