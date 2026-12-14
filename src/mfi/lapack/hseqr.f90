module mfi_lapack_hseqr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HSEQR.
!> Supports s, d, c, z.
!> See also:
!> [[f77_hseqr:shseqr]], [[f77_hseqr:dhseqr]], [[f77_hseqr:chseqr]], [[f77_hseqr:zhseqr]].
interface mfi_hseqr
    module procedure :: mfi_shseqr
    module procedure :: mfi_dhseqr
    module procedure :: mfi_chseqr
    module procedure :: mfi_zhseqr
end interface

contains

!> Modern interface for [[f77_hseqr:f77_hseqr]].
!> See also: [[mfi_hseqr]], [[f77_hseqr]].
!> Computes the eigenvalues (`job='E'`, the default) and, optionally, the
!> Schur factorization (`job='S'`) of an upper Hessenberg matrix `h`.
!> `ilo`/`ihi` (optional, default `1`/`n`) come from [[mfi_gebal]].
!>
!> For real types the eigenvalues are returned as `wr`/`wi` (conjugate
!> pairs for complex eigenvalues) and `z` (optional) accumulates the Schur
!> vectors (`compz='I'`).
!>
!> `info` follows the LAPACK convention (`> 0`: the QR algorithm failed to
!> converge); MFI's errors are `-1000` (allocation failure) and `-1001`
!> (invalid range or short eigenvalue buffer).
pure subroutine mfi_shseqr(h, wr, wi, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: h(:,:)
    real(REAL32), intent(out) :: wr(:)
    real(REAL32), intent(out) :: wi(:)
    real(REAL32), intent(inout), optional, target :: z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldh, ldz, lwork, allocation_status, deallocation_status
    character :: local_compz
    real(REAL32), pointer :: work(:), local_z(:,:)
    real(REAL32) :: s_work(1)
    real(REAL32), target :: s_z(1,1)
    work => null()
    local_z => s_z
    n = size(h,2)
    ldh = max(1,size(h,1))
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
        local_job = 'E'
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        local_compz = 'I'
        ldz = max(1,size(z,1))
        local_z => z
    else
        local_compz = 'N'
        ldz = 1
        local_z => s_z
    end if
    if (size(h,1) < n .or. size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, wr, wi, &
                      local_z, ldz, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, wr, wi, &
                              z, ldz, work, lwork, local_info)
        else
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, wr, wi, &
                              local_z, ldz, work, lwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hseqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hseqr:f77_hseqr]].
!> See also: [[mfi_hseqr]], [[f77_hseqr]].
!> Computes the eigenvalues (`job='E'`, the default) and, optionally, the
!> Schur factorization (`job='S'`) of an upper Hessenberg matrix `h`.
!> `ilo`/`ihi` (optional, default `1`/`n`) come from [[mfi_gebal]].
!>
!> For real types the eigenvalues are returned as `wr`/`wi` (conjugate
!> pairs for complex eigenvalues) and `z` (optional) accumulates the Schur
!> vectors (`compz='I'`).
!>
!> `info` follows the LAPACK convention (`> 0`: the QR algorithm failed to
!> converge); MFI's errors are `-1000` (allocation failure) and `-1001`
!> (invalid range or short eigenvalue buffer).
pure subroutine mfi_dhseqr(h, wr, wi, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: h(:,:)
    real(REAL64), intent(out) :: wr(:)
    real(REAL64), intent(out) :: wi(:)
    real(REAL64), intent(inout), optional, target :: z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldh, ldz, lwork, allocation_status, deallocation_status
    character :: local_compz
    real(REAL64), pointer :: work(:), local_z(:,:)
    real(REAL64) :: s_work(1)
    real(REAL64), target :: s_z(1,1)
    work => null()
    local_z => s_z
    n = size(h,2)
    ldh = max(1,size(h,1))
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
        local_job = 'E'
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        local_compz = 'I'
        ldz = max(1,size(z,1))
        local_z => z
    else
        local_compz = 'N'
        ldz = 1
        local_z => s_z
    end if
    if (size(h,1) < n .or. size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, wr, wi, &
                      local_z, ldz, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, wr, wi, &
                              z, ldz, work, lwork, local_info)
        else
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, wr, wi, &
                              local_z, ldz, work, lwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hseqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hseqr:f77_hseqr]].
!> See also: [[mfi_hseqr]], [[f77_hseqr]].
!> Computes the eigenvalues (`job='E'`, the default) and, optionally, the
!> Schur factorization (`job='S'`) of an upper Hessenberg matrix `h`.
!> `ilo`/`ihi` (optional, default `1`/`n`) come from [[mfi_gebal]].
!>
!> `z` (optional) accumulates the Schur vectors (`compz='I'`, i.e. it is
!> initialized here); use the f77 interface to update existing vectors.
!>
!> `info` follows the LAPACK convention (`> 0`: the QR algorithm failed to
!> converge); MFI's errors are `-1000` (allocation failure) and `-1001`
!> (invalid range or short eigenvalue buffer).
pure subroutine mfi_chseqr(h, w, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: h(:,:)
    complex(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(inout), optional, target :: z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldh, ldz, lwork, allocation_status, deallocation_status
    character :: local_compz
    complex(REAL32), pointer :: work(:), local_z(:,:)
    complex(REAL32) :: s_work(1)
    complex(REAL32), target :: s_z(1,1)
    work => null()
    local_z => s_z
    n = size(h,2)
    ldh = max(1,size(h,1))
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
        local_job = 'E'
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        local_compz = 'I'
        ldz = max(1,size(z,1))
        local_z => z
    else
        local_compz = 'N'
        ldz = 1
        local_z => s_z
    end if
    if (size(h,1) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, w, &
                      local_z, ldz, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, w, &
                              z, ldz, work, lwork, local_info)
        else
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, w, &
                              local_z, ldz, work, lwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hseqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hseqr:f77_hseqr]].
!> See also: [[mfi_hseqr]], [[f77_hseqr]].
!> Computes the eigenvalues (`job='E'`, the default) and, optionally, the
!> Schur factorization (`job='S'`) of an upper Hessenberg matrix `h`.
!> `ilo`/`ihi` (optional, default `1`/`n`) come from [[mfi_gebal]].
!>
!> `z` (optional) accumulates the Schur vectors (`compz='I'`, i.e. it is
!> initialized here); use the f77 interface to update existing vectors.
!>
!> `info` follows the LAPACK convention (`> 0`: the QR algorithm failed to
!> converge); MFI's errors are `-1000` (allocation failure) and `-1001`
!> (invalid range or short eigenvalue buffer).
pure subroutine mfi_zhseqr(h, w, z, job, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: h(:,:)
    complex(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(inout), optional, target :: z(:,:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldh, ldz, lwork, allocation_status, deallocation_status
    character :: local_compz
    complex(REAL64), pointer :: work(:), local_z(:,:)
    complex(REAL64) :: s_work(1)
    complex(REAL64), target :: s_z(1,1)
    work => null()
    local_z => s_z
    n = size(h,2)
    ldh = max(1,size(h,1))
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
        local_job = 'E'
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        local_compz = 'I'
        ldz = max(1,size(z,1))
        local_z => z
    else
        local_compz = 'N'
        ldz = 1
        local_z => s_z
    end if
    if (size(h,1) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, w, &
                      local_z, ldz, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, w, &
                              z, ldz, work, lwork, local_info)
        else
            call f77_hseqr(local_job, local_compz, n, local_ilo, local_ihi, h, ldh, w, &
                              local_z, ldz, work, lwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hseqr', local_info)
    end if
end subroutine
end module

