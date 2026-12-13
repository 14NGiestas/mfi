module mfi_lapack_gebak
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEBAK.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gebak:sgebak]], [[f77_gebak:dgebak]], [[f77_gebak:cgebak]], [[f77_gebak:zgebak]].
interface mfi_gebak
    module procedure :: mfi_sgebak
    module procedure :: mfi_dgebak
    module procedure :: mfi_cgebak
    module procedure :: mfi_zgebak
end interface

contains

!> Modern interface for [[f77_gebak:f77_gebak]].
!> See also: [[mfi_gebak]], [[f77_gebak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix balanced by
!> [[mfi_gebal]]: `scale`, `ilo` and `ihi` are its outputs. `job`
!> (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`, and
!> `side` (`'L'` default, like LAPACK95) whether the left or right
!> eigenvectors are transformed (`v` is scaled by `scale` or `1/scale`).
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range, or short `scale`).
pure subroutine mfi_sgebak(v, scale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: v(:,:)
    real(REAL32), intent(in) :: scale(:)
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
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(scale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_gebak(local_job, local_side, n, local_ilo, local_ihi, scale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebak', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebak:f77_gebak]].
!> See also: [[mfi_gebak]], [[f77_gebak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix balanced by
!> [[mfi_gebal]]: `scale`, `ilo` and `ihi` are its outputs. `job`
!> (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`, and
!> `side` (`'L'` default, like LAPACK95) whether the left or right
!> eigenvectors are transformed (`v` is scaled by `scale` or `1/scale`).
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range, or short `scale`).
pure subroutine mfi_dgebak(v, scale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: v(:,:)
    real(REAL64), intent(in) :: scale(:)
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
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(scale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_gebak(local_job, local_side, n, local_ilo, local_ihi, scale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebak', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebak:f77_gebak]].
!> See also: [[mfi_gebak]], [[f77_gebak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix balanced by
!> [[mfi_gebal]]: `scale`, `ilo` and `ihi` are its outputs. `job`
!> (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`, and
!> `side` (`'L'` default, like LAPACK95) whether the left or right
!> eigenvectors are transformed (`v` is scaled by `scale` or `1/scale`).
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range, or short `scale`).
pure subroutine mfi_cgebak(v, scale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: v(:,:)
    real(REAL32), intent(in) :: scale(:)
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
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(scale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_gebak(local_job, local_side, n, local_ilo, local_ihi, scale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebak', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebak:f77_gebak]].
!> See also: [[mfi_gebak]], [[f77_gebak]].
!> Back-transforms the eigenvectors `v` (`n x m`) of a matrix balanced by
!> [[mfi_gebal]]: `scale`, `ilo` and `ihi` are its outputs. `job`
!> (`'B'` default) selects permutation+scaling, `'P'`, `'S'` or `'N'`, and
!> `side` (`'L'` default, like LAPACK95) whether the left or right
!> eigenvectors are transformed (`v` is scaled by `scale` or `1/scale`).
!>
!> `info` follows the LAPACK convention; MFI's error is `-1001` (invalid
!> `job`/`side`/range, or short `scale`).
pure subroutine mfi_zgebak(v, scale, ilo, ihi, job, side, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: v(:,:)
    real(REAL64), intent(in) :: scale(:)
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
    if (index('NnPpSsBb', local_job) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
    else if (size(scale) < n) then
        local_info = -1001
    else if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
             local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
    else
        call f77_gebak(local_job, local_side, n, local_ilo, local_ihi, scale, m, v, ldv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebak', local_info)
    end if
end subroutine
end module

