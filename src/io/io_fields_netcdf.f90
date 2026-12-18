#include "tlab_error.h"

module IO_Fields_NetCDF
    use TLab_Constants, only: wp, wi
    use TLab_WorkFlow, only: TLab_Stop, TLab_Log, TLab_Error
    use TLab_Pointers_3D, only: pointers3d_dt
    use NETCDF
    implicit none
    private

    public :: IO_Write_NETCDF
    public :: IO_Read_NETCDF

contains
    ! ###################################################################
    ! ###################################################################
    subroutine IO_WRITE_NETCDF(fname, itime, rtime, x, y, z, vars)
        character(len=*), intent(in) :: fname
        integer(wi), intent(in) :: itime
        real(wp), intent(in) :: rtime
        real(wp), intent(in) :: x(:), y(:), z(:)
        type(pointers3d_dt), intent(in) :: vars(:)

        ! -------------------------------------------------------------------
        integer fid, dtid, dxid, dyid, dzid, tid, xid, yid, zid, itid
        integer, allocatable :: vid(:)
        integer iv

        ! ###################################################################
#ifdef USE_MPI
        call TLab_Error(__FILE__//'NETCDF IO not implemented in parallel mode.')
        call TLab_Stop(DNS_ERROR_UNDEVELOP)
#endif

        call TLab_Log('Writing '//trim(adjustl(fname))//'...')

        call NC_CHECK(NF90_CREATE(trim(adjustl(fname))//'.nc', NF90_NETCDF4, fid))

        call NC_CHECK(NF90_DEF_DIM(fid, "t", NF90_UNLIMITED, dtid))
        call NC_CHECK(NF90_DEF_DIM(fid, "x", size(x), dxid))
        call NC_CHECK(NF90_DEF_DIM(fid, "y", size(y), dyid))
        call NC_CHECK(NF90_DEF_DIM(fid, "z", size(z), dzid))

        call NC_CHECK(Nf90_DEF_VAR(fid, "t", NF90_FLOAT, (/dtid/), tid))
        call NC_CHECK(Nf90_DEF_VAR(fid, "x", NF90_FLOAT, (/dxid/), xid))
        call NC_CHECK(Nf90_DEF_VAR(fid, "y", NF90_FLOAT, (/dyid/), yid))
        call NC_CHECK(Nf90_DEF_VAR(fid, "z", NF90_FLOAT, (/dzid/), zid))
        call NC_CHECK(Nf90_DEF_VAR(fid, "it", NF90_INT, (/dtid/), itid))

        if (allocated(vid)) deallocate (vid)
        allocate (vid(size(vars)))
        do iv = 1, size(vars)
            call NC_CHECK(Nf90_DEF_VAR(fid, trim(adjustl(vars(iv)%tag)), NF90_FLOAT, (/dxid, dyid, dzid, dtid/), vid(iv)))
        end do

        call NC_CHECK(NF90_ENDDEF(fid))

        call NC_CHECK(NF90_PUT_VAR(fid, tid, SNGL(rtime)))
        call NC_CHECK(NF90_PUT_VAR(fid, itid, itime))
        call NC_CHECK(NF90_PUT_VAR(fid, xid, SNGL(x)))
        call NC_CHECK(NF90_PUT_VAR(fid, yid, SNGL(y)))
        call NC_CHECK(NF90_PUT_VAR(fid, zid, SNGL(z)))
        do iv = 1, size(vars)
            call NC_CHECK(NF90_PUT_VAR(fid, vid(iv), SNGL(vars(iv)%field(1:size(x), 1:size(y), 1:size(z)))))
        end do
        call NC_CHECK(NF90_CLOSE(fid))

        return
    end subroutine IO_WRITE_NETCDF

    ! ###################################################################
    ! ###################################################################
    subroutine IO_Read_NETCDF(fname, rtime, vars)
        use TLab_Constants, only: sp
        use TLab_Arrays, only: wrk3d
        use, intrinsic :: iso_c_binding, only: c_f_pointer, c_loc
        character(len=*), intent(in) :: fname
        real(wp), intent(out) :: rtime
        type(pointers3d_dt), intent(out) :: vars(:)

        ! -------------------------------------------------------------------
        integer fid, tid, xid, yid, zid, itid
        integer nx, ny, nz
        real(sp) rtime_loc
        real(sp), pointer :: s_wrk(:, :, :) => null()
        integer, allocatable :: vid(:)
        integer iv

        ! ###################################################################
#ifdef USE_MPI
        call TLab_Error(__FILE__//'NETCDF IO not implemented in parallel mode.')
        call TLab_Stop(DNS_ERROR_UNDEVELOP)
#endif

        call TLab_Log('Reading '//trim(adjustl(fname))//'...')

        call NC_CHECK(NF90_OPEN(trim(adjustl(fname))//'.nc', NF90_NETCDF4, fid))

        call NC_CHECK(NF90_INQ_VARID(fid, "t", tid))
        call NC_CHECK(NF90_INQ_VARID(fid, "x", xid))
        call NC_CHECK(NF90_INQ_VARID(fid, "y", yid))
        call NC_CHECK(NF90_INQ_VARID(fid, "z", zid))
        if (allocated(vid)) deallocate (vid)
        allocate (vid(size(vars)))
        do iv = 1, size(vars)
            call NC_CHECK(NF90_INQ_VARID(fid, trim(adjustl(vars(iv)%tag)), vid(iv)))
        end do

        call NC_CHECK(Nf90_INQUIRE_DIMENSION(fid, xid, len=nx))
        call NC_CHECK(Nf90_INQUIRE_DIMENSION(fid, yid, len=ny))
        call NC_CHECK(Nf90_INQUIRE_DIMENSION(fid, zid, len=nz))
        call c_f_pointer(c_loc(wrk3d), s_wrk, shape=[nx, ny, nz])

        call NC_CHECK(NF90_GET_VAR(fid, tid, rtime_loc))
        rtime = real(rtime_loc, wp)
        do iv = 1, size(vars)
            call NC_CHECK(NF90_GET_VAR(fid, vid(iv), s_wrk))
            vars(iv)%field = real(s_wrk, wp)
        end do
        call NC_CHECK(NF90_CLOSE(fid))

        return
    end subroutine IO_Read_NETCDF

    ! ###################################################################
    ! ###################################################################
    subroutine NC_CHECK(status)
        integer, intent(in) :: status

        if (status /= nf90_noerr) then
            call TLab_Error('NETCDF error signal '//trim(adjustl(NF90_STRERROR(status))))
            call TLab_Stop(DNS_ERROR_UNDEVELOP)
        end if

        return
    end subroutine NC_CHECK

end module
