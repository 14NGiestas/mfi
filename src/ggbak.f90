module mfi_lapack_ggbak
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGBAK.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggbak:sggbak]], [[f77_ggbak:dggbak]], [[f77_ggbak:cggbak]], [[f77_ggbak:zggbak]].
interface mfi_ggbak
    module procedure :: mfi_sggbak
    module procedure :: mfi_dggbak
    module procedure :: mfi_cggbak
    module procedure :: mfi_zggbak
end interface

contains

!> Modern interface for [[f77_ggbak:f77_ggbak]].
!> See also: [[mfi_ggbak]], [[f77_ggbak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix pair balanced by
!> `?ggbal`: `lscale`, `rscale`, `ilo` and `ihi` are its outputs.
!>
!> `job` (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`;
!> `side` (`'L'` default, like LAPACK95) whether left or right eigenvectors
!> are transformed.
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range or short `lscale`/`rscale`).
pure subroutine mfi_sggbak(v, lscale, rscale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: v(:,:)
    real(REAL32), intent(in) :: lscale(:)
    real(REAL32), intent(in) :: rscale(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    character, intent(in), optional :: job
    character :: local_job
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, ldv
    n = size(v,1)
    m = size(v,2)
    ldv = max(1,size(v,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(lscale) < n .or. size(rscale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_ggbak(local_job, local_side, n, local_ilo, local_ihi, lscale, rscale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbak', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggbak:f77_ggbak]].
!> See also: [[mfi_ggbak]], [[f77_ggbak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix pair balanced by
!> `?ggbal`: `lscale`, `rscale`, `ilo` and `ihi` are its outputs.
!>
!> `job` (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`;
!> `side` (`'L'` default, like LAPACK95) whether left or right eigenvectors
!> are transformed.
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range or short `lscale`/`rscale`).
pure subroutine mfi_dggbak(v, lscale, rscale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: v(:,:)
    real(REAL64), intent(in) :: lscale(:)
    real(REAL64), intent(in) :: rscale(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    character, intent(in), optional :: job
    character :: local_job
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, ldv
    n = size(v,1)
    m = size(v,2)
    ldv = max(1,size(v,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(lscale) < n .or. size(rscale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_ggbak(local_job, local_side, n, local_ilo, local_ihi, lscale, rscale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbak', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggbak:f77_ggbak]].
!> See also: [[mfi_ggbak]], [[f77_ggbak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix pair balanced by
!> `?ggbal`: `lscale`, `rscale`, `ilo` and `ihi` are its outputs.
!>
!> `job` (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`;
!> `side` (`'L'` default, like LAPACK95) whether left or right eigenvectors
!> are transformed.
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range or short `lscale`/`rscale`).
pure subroutine mfi_cggbak(v, lscale, rscale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: v(:,:)
    real(REAL32), intent(in) :: lscale(:)
    real(REAL32), intent(in) :: rscale(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    character, intent(in), optional :: job
    character :: local_job
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, ldv
    n = size(v,1)
    m = size(v,2)
    ldv = max(1,size(v,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(lscale) < n .or. size(rscale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_ggbak(local_job, local_side, n, local_ilo, local_ihi, lscale, rscale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbak', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggbak:f77_ggbak]].
!> See also: [[mfi_ggbak]], [[f77_ggbak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix pair balanced by
!> `?ggbal`: `lscale`, `rscale`, `ilo` and `ihi` are its outputs.
!>
!> `job` (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`;
!> `side` (`'L'` default, like LAPACK95) whether left or right eigenvectors
!> are transformed.
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range or short `lscale`/`rscale`).
pure subroutine mfi_zggbak(v, lscale, rscale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: v(:,:)
    real(REAL64), intent(in) :: lscale(:)
    real(REAL64), intent(in) :: rscale(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    character, intent(in), optional :: job
    character :: local_job
    character, intent(in), optional :: side
    character :: local_side
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, ldv
    n = size(v,1)
    m = size(v,2)
    ldv = max(1,size(v,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(lscale) < n .or. size(rscale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_ggbak(local_job, local_side, n, local_ilo, local_ihi, lscale, rscale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbak', local_info)
    end if
end subroutine
end module

