module mfi_lapack_tpttr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TPTTR.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tpttr:stpttr]], [[f77_tpttr:dtpttr]], [[f77_tpttr:ctpttr]], [[f77_tpttr:ztpttr]].
interface mfi_tpttr
    module procedure :: mfi_stpttr
    module procedure :: mfi_dtpttr
    module procedure :: mfi_ctpttr
    module procedure :: mfi_ztpttr
end interface

contains

!> Modern interface for [[f77_tpttr:f77_tpttr]].
!> See also: [[mfi_tpttr]], [[f77_tpttr]].
!> Converts a triangular matrix from packed storage (`ap`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_stpttr(ap, a, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(size(ap), wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(size(ap),int64))
        n = n + 1
    end do
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tpttr(local_uplo, n, ap, a, max(1,size(a,1)), local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpttr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tpttr:f77_tpttr]].
!> See also: [[mfi_tpttr]], [[f77_tpttr]].
!> Converts a triangular matrix from packed storage (`ap`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_dtpttr(ap, a, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(size(ap), wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(size(ap),int64))
        n = n + 1
    end do
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tpttr(local_uplo, n, ap, a, max(1,size(a,1)), local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpttr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tpttr:f77_tpttr]].
!> See also: [[mfi_tpttr]], [[f77_tpttr]].
!> Converts a triangular matrix from packed storage (`ap`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_ctpttr(ap, a, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(size(ap), wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(size(ap),int64))
        n = n + 1
    end do
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tpttr(local_uplo, n, ap, a, max(1,size(a,1)), local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpttr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tpttr:f77_tpttr]].
!> See also: [[mfi_tpttr]], [[f77_tpttr]].
!> Converts a triangular matrix from packed storage (`ap`, `n(n+1)/2`
!> elements; `n` is derived from it) to full storage (`a`, `n x n`).
pure subroutine mfi_ztpttr(ap, a, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer n
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(size(ap), wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(size(ap),int64))
        n = n + 1
    end do
    if (index('UuLl', local_uplo) == 0 .or. size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tpttr(local_uplo, n, ap, a, max(1,size(a,1)), local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpttr', local_info)
    end if
end subroutine
end module

