module mfi_lapack_geevx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEEVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geevx:sgeevx]], [[f77_geevx:dgeevx]], [[f77_geevx:cgeevx]], [[f77_geevx:zgeevx]].
interface mfi_geevx
    module procedure :: mfi_sgeevx
    module procedure :: mfi_dgeevx
    module procedure :: mfi_cgeevx
    module procedure :: mfi_zgeevx
end interface

contains

!> Modern interface for [[f77_geevx:f77_geevx]].
!> See also: [[mfi_geevx]], [[f77_geevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix, together with reciprocal condition numbers and error
!> bounds. Like `mfi_geev`, real types return the eigenvalues as `wr`
!> (real part) and `wi` (imaginary part) and pack the eigenvectors of a
!> conjugate pair in two consecutive columns; complex types return `w`.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` right eigenvectors, `'B'` both. LAPACK
!> requires both eigenvector sets to be computed for `'E'`/`'B'`, so
!> they are computed internally when the caller does not ask for them.
!>
!> `vl`/`vr`, when present, must be at least `n x n`; the eigenvectors
!> of a conjugate pair are stored packed as in `mfi_geev`.
!>
!> `scale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm` is the one-norm of the
!> balanced matrix. `rconde`/`rcondv` are set to zero when the selected
!> `sense` does not compute them.
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: the QR algorithm failed to converge);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sgeevx(a, wr, wi, balanc, sense, vl, vr, scale, abnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: wr(:)
    real(REAL32), intent(out) :: wi(:)
    real(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL32), intent(out), optional :: scale(:), rconde(:), rcondv(:), abnrm
    integer,     intent(out), optional :: ilo, ihi
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: own_vl, own_vr, need_vectors
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: local_scale(:), local_rconde(:), local_rcondv(:)
    real(REAL32) :: local_abnrm
    integer :: local_ilo, local_ihi
    integer,     pointer :: iwork(:)
    own_vl = .false.
    own_vr = .false.
    need_vectors = .false.
    local_vl => null()
    local_vr => null()
    work => null()
    local_scale => null()
    local_rconde => null()
    local_rcondv => null()
    iwork => null()
    allocation_status = 0
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(scale)) then
        if (size(scale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (index('EeBb', local_sense) > 0) need_vectors = .true.
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else if (need_vectors) then
        allocate(local_vl(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vl = .true.
        ldvl = max(1,n)
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else if (need_vectors) then
        allocate(local_vr(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vr = .true.
        ldvr = max(1,n)
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_scale(max(1,n)), local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_scale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(iwork(max(1,2*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, wr, wi, local_vl, ldvl, &
                      local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                      local_rconde, local_rcondv, s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, wr, wi, local_vl, ldvl, &
                          local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                          local_rconde, local_rcondv, work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (local_info /= -1000) then
        if (present(scale) .and. associated(local_scale)) scale(1:n) = local_scale(1:n)
        if (present(rconde) .and. associated(local_rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv) .and. associated(local_rcondv)) rcondv(1:n) = local_rcondv(1:n)
    end if
    if (present(abnrm)) abnrm = local_abnrm
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (own_vl .and. associated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (own_vr .and. associated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_scale)) deallocate(local_scale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geevx:f77_geevx]].
!> See also: [[mfi_geevx]], [[f77_geevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix, together with reciprocal condition numbers and error
!> bounds. Like `mfi_geev`, real types return the eigenvalues as `wr`
!> (real part) and `wi` (imaginary part) and pack the eigenvectors of a
!> conjugate pair in two consecutive columns; complex types return `w`.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` right eigenvectors, `'B'` both. LAPACK
!> requires both eigenvector sets to be computed for `'E'`/`'B'`, so
!> they are computed internally when the caller does not ask for them.
!>
!> `vl`/`vr`, when present, must be at least `n x n`; the eigenvectors
!> of a conjugate pair are stored packed as in `mfi_geev`.
!>
!> `scale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm` is the one-norm of the
!> balanced matrix. `rconde`/`rcondv` are set to zero when the selected
!> `sense` does not compute them.
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: the QR algorithm failed to converge);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dgeevx(a, wr, wi, balanc, sense, vl, vr, scale, abnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: wr(:)
    real(REAL64), intent(out) :: wi(:)
    real(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL64), intent(out), optional :: scale(:), rconde(:), rcondv(:), abnrm
    integer,     intent(out), optional :: ilo, ihi
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: own_vl, own_vr, need_vectors
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: local_scale(:), local_rconde(:), local_rcondv(:)
    real(REAL64) :: local_abnrm
    integer :: local_ilo, local_ihi
    integer,     pointer :: iwork(:)
    own_vl = .false.
    own_vr = .false.
    need_vectors = .false.
    local_vl => null()
    local_vr => null()
    work => null()
    local_scale => null()
    local_rconde => null()
    local_rcondv => null()
    iwork => null()
    allocation_status = 0
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(scale)) then
        if (size(scale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (index('EeBb', local_sense) > 0) need_vectors = .true.
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else if (need_vectors) then
        allocate(local_vl(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vl = .true.
        ldvl = max(1,n)
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else if (need_vectors) then
        allocate(local_vr(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vr = .true.
        ldvr = max(1,n)
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_scale(max(1,n)), local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_scale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(iwork(max(1,2*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, wr, wi, local_vl, ldvl, &
                      local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                      local_rconde, local_rcondv, s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, wr, wi, local_vl, ldvl, &
                          local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                          local_rconde, local_rcondv, work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (local_info /= -1000) then
        if (present(scale) .and. associated(local_scale)) scale(1:n) = local_scale(1:n)
        if (present(rconde) .and. associated(local_rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv) .and. associated(local_rcondv)) rcondv(1:n) = local_rcondv(1:n)
    end if
    if (present(abnrm)) abnrm = local_abnrm
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (own_vl .and. associated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (own_vr .and. associated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_scale)) deallocate(local_scale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geevx:f77_geevx]].
!> See also: [[mfi_geevx]], [[f77_geevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix, together with reciprocal condition numbers and error
!> bounds. Like `mfi_geev`, real types return the eigenvalues as `wr`
!> (real part) and `wi` (imaginary part) and pack the eigenvectors of a
!> conjugate pair in two consecutive columns; complex types return `w`.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` right eigenvectors, `'B'` both. LAPACK
!> requires both eigenvector sets to be computed for `'E'`/`'B'`, so
!> they are computed internally when the caller does not ask for them.
!>
!> `vl`/`vr`, when present, must be at least `n x n`; the eigenvectors
!> of a conjugate pair are stored packed as in `mfi_geev`.
!>
!> `scale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm` is the one-norm of the
!> balanced matrix. `rconde`/`rcondv` are set to zero when the selected
!> `sense` does not compute them.
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: the QR algorithm failed to converge);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cgeevx(a, w, balanc, sense, vl, vr, scale, abnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL32), intent(out), optional :: scale(:), rconde(:), rcondv(:), abnrm
    integer,     intent(out), optional :: ilo, ihi
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: own_vl, own_vr, need_vectors
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: local_scale(:), local_rconde(:), local_rcondv(:)
    real(REAL32) :: local_abnrm
    integer :: local_ilo, local_ihi
    real(REAL32), pointer :: rwork(:)
    own_vl = .false.
    own_vr = .false.
    need_vectors = .false.
    local_vl => null()
    local_vr => null()
    work => null()
    local_scale => null()
    local_rconde => null()
    local_rcondv => null()
    rwork => null()
    allocation_status = 0
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(scale)) then
        if (size(scale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (index('EeBb', local_sense) > 0) need_vectors = .true.
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else if (need_vectors) then
        allocate(local_vl(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vl = .true.
        ldvl = max(1,n)
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else if (need_vectors) then
        allocate(local_vr(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vr = .true.
        ldvr = max(1,n)
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_scale(max(1,n)), local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_scale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, w, local_vl, ldvl, &
                      local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                      local_rconde, local_rcondv, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, w, local_vl, ldvl, &
                          local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                          local_rconde, local_rcondv, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (local_info /= -1000) then
        if (present(scale) .and. associated(local_scale)) scale(1:n) = local_scale(1:n)
        if (present(rconde) .and. associated(local_rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv) .and. associated(local_rcondv)) rcondv(1:n) = local_rcondv(1:n)
    end if
    if (present(abnrm)) abnrm = local_abnrm
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (own_vl .and. associated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (own_vr .and. associated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_scale)) deallocate(local_scale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geevx:f77_geevx]].
!> See also: [[mfi_geevx]], [[f77_geevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix, together with reciprocal condition numbers and error
!> bounds. Like `mfi_geev`, real types return the eigenvalues as `wr`
!> (real part) and `wi` (imaginary part) and pack the eigenvectors of a
!> conjugate pair in two consecutive columns; complex types return `w`.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` right eigenvectors, `'B'` both. LAPACK
!> requires both eigenvector sets to be computed for `'E'`/`'B'`, so
!> they are computed internally when the caller does not ask for them.
!>
!> `vl`/`vr`, when present, must be at least `n x n`; the eigenvectors
!> of a conjugate pair are stored packed as in `mfi_geev`.
!>
!> `scale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm` is the one-norm of the
!> balanced matrix. `rconde`/`rcondv` are set to zero when the selected
!> `sense` does not compute them.
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: the QR algorithm failed to converge);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zgeevx(a, w, balanc, sense, vl, vr, scale, abnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL64), intent(out), optional :: scale(:), rconde(:), rcondv(:), abnrm
    integer,     intent(out), optional :: ilo, ihi
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: own_vl, own_vr, need_vectors
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: local_scale(:), local_rconde(:), local_rcondv(:)
    real(REAL64) :: local_abnrm
    integer :: local_ilo, local_ihi
    real(REAL64), pointer :: rwork(:)
    own_vl = .false.
    own_vr = .false.
    need_vectors = .false.
    local_vl => null()
    local_vr => null()
    work => null()
    local_scale => null()
    local_rconde => null()
    local_rcondv => null()
    rwork => null()
    allocation_status = 0
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(scale)) then
        if (size(scale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (index('EeBb', local_sense) > 0) need_vectors = .true.
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else if (need_vectors) then
        allocate(local_vl(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vl = .true.
        ldvl = max(1,n)
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else if (need_vectors) then
        allocate(local_vr(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_vr = .true.
        ldvr = max(1,n)
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_scale(max(1,n)), local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_scale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, w, local_vl, ldvl, &
                      local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                      local_rconde, local_rcondv, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, w, local_vl, ldvl, &
                          local_vr, ldvr, local_ilo, local_ihi, local_scale, local_abnrm, &
                          local_rconde, local_rcondv, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (local_info /= -1000) then
        if (present(scale) .and. associated(local_scale)) scale(1:n) = local_scale(1:n)
        if (present(rconde) .and. associated(local_rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv) .and. associated(local_rcondv)) rcondv(1:n) = local_rcondv(1:n)
    end if
    if (present(abnrm)) abnrm = local_abnrm
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (own_vl .and. associated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (own_vr .and. associated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_scale)) deallocate(local_scale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geevx', local_info)
    end if
end subroutine
end module

