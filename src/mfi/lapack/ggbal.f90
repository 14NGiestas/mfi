module mfi_lapack_ggbal
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGBAL.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggbal:sggbal]], [[f77_ggbal:dggbal]], [[f77_ggbal:cggbal]], [[f77_ggbal:zggbal]].
interface mfi_ggbal
    module procedure :: mfi_sggbal
    module procedure :: mfi_dggbal
    module procedure :: mfi_cggbal
    module procedure :: mfi_zggbal
end interface

contains

!> Modern interface for [[f77_ggbal:f77_ggbal]].
!> See also: [[mfi_ggbal]], [[f77_ggbal]].
!> Balances a pair of general matrices `(A,B)` by permuting and scaling.
!> `job` (default `'B'`) selects permutation (`'P'`), scaling (`'S'`), both
!> (`'B'`) or none (`'N'`). Outputs `ilo`, `ihi`, `lscale`, and `rscale` are
!> needed by `?ggbak`.
pure subroutine mfi_sggbal(a, b, job, lscale, rscale, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: job
    character :: local_job
    real(REAL32), intent(out), optional :: lscale(:), rscale(:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, i_stat, lwork
    real(REAL32), allocatable :: sl(:), sr(:), work(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
    else if (present(lscale) .and. size(lscale) < n) then
        local_info = -1001
    else if (present(rscale) .and. size(rscale) < n) then
        local_info = -1001
    else
        lwork = max(1,6*n)
        allocate(sl(max(1,n)), sr(max(1,n)), work(lwork), stat=i_stat)
        if (i_stat /= 0) then
            local_info = -1000
        else
            call f77_ggbal(local_job, n, a, lda, b, ldb, local_ilo, local_ihi, sl, sr, work, local_info)
            if (present(lscale)) lscale(:n) = sl(:n)
            if (present(rscale)) rscale(:n) = sr(:n)
            deallocate(sl, sr, work, stat=i_stat)
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbal', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggbal:f77_ggbal]].
!> See also: [[mfi_ggbal]], [[f77_ggbal]].
!> Balances a pair of general matrices `(A,B)` by permuting and scaling.
!> `job` (default `'B'`) selects permutation (`'P'`), scaling (`'S'`), both
!> (`'B'`) or none (`'N'`). Outputs `ilo`, `ihi`, `lscale`, and `rscale` are
!> needed by `?ggbak`.
pure subroutine mfi_dggbal(a, b, job, lscale, rscale, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: job
    character :: local_job
    real(REAL64), intent(out), optional :: lscale(:), rscale(:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, i_stat, lwork
    real(REAL64), allocatable :: sl(:), sr(:), work(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
    else if (present(lscale) .and. size(lscale) < n) then
        local_info = -1001
    else if (present(rscale) .and. size(rscale) < n) then
        local_info = -1001
    else
        lwork = max(1,6*n)
        allocate(sl(max(1,n)), sr(max(1,n)), work(lwork), stat=i_stat)
        if (i_stat /= 0) then
            local_info = -1000
        else
            call f77_ggbal(local_job, n, a, lda, b, ldb, local_ilo, local_ihi, sl, sr, work, local_info)
            if (present(lscale)) lscale(:n) = sl(:n)
            if (present(rscale)) rscale(:n) = sr(:n)
            deallocate(sl, sr, work, stat=i_stat)
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbal', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggbal:f77_ggbal]].
!> See also: [[mfi_ggbal]], [[f77_ggbal]].
!> Balances a pair of general matrices `(A,B)` by permuting and scaling.
!> `job` (default `'B'`) selects permutation (`'P'`), scaling (`'S'`), both
!> (`'B'`) or none (`'N'`). Outputs `ilo`, `ihi`, `lscale`, and `rscale` are
!> needed by `?ggbak`.
pure subroutine mfi_cggbal(a, b, job, lscale, rscale, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: job
    character :: local_job
    real(REAL32), intent(out), optional :: lscale(:), rscale(:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, i_stat, lwork
    real(REAL32), allocatable :: sl(:), sr(:), work(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
    else if (present(lscale) .and. size(lscale) < n) then
        local_info = -1001
    else if (present(rscale) .and. size(rscale) < n) then
        local_info = -1001
    else
        lwork = max(1,6*n)
        allocate(sl(max(1,n)), sr(max(1,n)), work(lwork), stat=i_stat)
        if (i_stat /= 0) then
            local_info = -1000
        else
            call f77_ggbal(local_job, n, a, lda, b, ldb, local_ilo, local_ihi, sl, sr, work, local_info)
            if (present(lscale)) lscale(:n) = sl(:n)
            if (present(rscale)) rscale(:n) = sr(:n)
            deallocate(sl, sr, work, stat=i_stat)
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbal', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggbal:f77_ggbal]].
!> See also: [[mfi_ggbal]], [[f77_ggbal]].
!> Balances a pair of general matrices `(A,B)` by permuting and scaling.
!> `job` (default `'B'`) selects permutation (`'P'`), scaling (`'S'`), both
!> (`'B'`) or none (`'N'`). Outputs `ilo`, `ihi`, `lscale`, and `rscale` are
!> needed by `?ggbak`.
pure subroutine mfi_zggbal(a, b, job, lscale, rscale, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: job
    character :: local_job
    real(REAL64), intent(out), optional :: lscale(:), rscale(:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, i_stat, lwork
    real(REAL64), allocatable :: sl(:), sr(:), work(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
    else if (present(lscale) .and. size(lscale) < n) then
        local_info = -1001
    else if (present(rscale) .and. size(rscale) < n) then
        local_info = -1001
    else
        lwork = max(1,6*n)
        allocate(sl(max(1,n)), sr(max(1,n)), work(lwork), stat=i_stat)
        if (i_stat /= 0) then
            local_info = -1000
        else
            call f77_ggbal(local_job, n, a, lda, b, ldb, local_ilo, local_ihi, sl, sr, work, local_info)
            if (present(lscale)) lscale(:n) = sl(:n)
            if (present(rscale)) rscale(:n) = sr(:n)
            deallocate(sl, sr, work, stat=i_stat)
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggbal', local_info)
    end if
end subroutine
end module

