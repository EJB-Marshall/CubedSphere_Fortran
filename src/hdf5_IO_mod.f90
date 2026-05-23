module hdf5_IO_mod
    use real_type_mod, only: dp
    use patch_mod
    use read_parameters_mod, only: aux1, aux2, aux3, R
    use hdf5
    implicit none

    integer(hid_t) :: file_id, time_dset_id, l2norm_dset_id, h3_x_norm_dset_id, h3_y_norm_dset_id, entropy_norm_dset_id
    integer(hid_t) :: patch_group_ids(6), soln_dset_ids(6)
    integer :: error
    integer :: nt_written = 0 ! Number of timesteps saved to file


    ! Note: error *should* return a *negative* value when a call is unsuccessful
    ! This code should be updated to clarify what all the HDF routines do, add error checks etc.
    ! For further details on the HDF library/functions see: https://davis.lbl.gov/Manuals/HDF5-1.6.5/RM_H5S.html

    contains 

    !####################################################
    !# Create HDF5 File, Groups etc.
    !####################################################
    subroutine initialise_hdf(filename, patches, buffer_size)
        implicit none
        character(len=*), intent(in) :: filename
        type(patch), intent(in) :: patches(6)
        integer, intent(in) :: buffer_size

        integer :: p, Nx, Ny, Nvar
        integer(hsize_t), dimension(4) :: dims_soln, maxdims_soln, chunk_dims_soln
        integer(hsize_t), dimension(2) :: dims_coords, grid_dims
        integer(hsize_t), dimension(1) :: dims_time, maxdims_time, chunk_dims_time
        integer(hsize_t), dimension(2) :: dims_norm, maxdims_norm, chunk_dims_norm
        integer(hsize_t), dimension(1) :: dims_entropy, maxdims_entropy, chunk_dims_entropy
        integer(hid_t) :: plist_soln, plist_time, plist_norm, plist_entropy  ! Property list for chunking
        integer(hid_t) :: soln_dspace_id, coord_dspace_id, coord_dset_id, time_dspace, norm_dspace, entropy_dspace
        integer(hid_t) :: comp_grid_dspace_id, comp_grid_dset_id
        integer(hid_t) :: aux_dspace_id, aux_dset_id
        integer(hid_t) :: radius_dspace_id, radius_dset_id
        character(len=256) :: folder
        character(len=64) :: patch_name
        real(dp) :: aux(3)


        nt_written = 0 ! Initialise variable

        ! Get dimensions of each patch grid
        Nx = patches(1)%cgrid%Nx
        Ny = patches(1)%cgrid%Ny
        Nvar = patches(1)%system%Nvar

        ! First we initialise the Fortran interface
        call h5open_f(error)

        ! Next, we create the HDF5 file
        folder = 'HDF_Files/'

        ! Create the HDF file
        call h5fcreate_f(trim(folder)//trim(filename), H5F_ACC_TRUNC_F, file_id, error)


        !##################################################
        !# Create groups and datasets for each patch
        !##################################################

        ! Dimension properties for dataspace of dataset
        dims_soln = (/ Nx, Ny, Nvar, 0 /)
        maxdims_soln = (/ int(Nx,8), int(Ny,8),int(Nvar,8),H5S_UNLIMITED_F /)
        chunk_dims_soln = (/ Nx,Ny, Nvar, buffer_size /)
        dims_coords = (/ Nx, Ny /)


        ! Create property list for chunking (required for unlimited dimensions)
        call h5pcreate_f(H5P_DATASET_CREATE_F, plist_soln, error)
        call h5pset_chunk_f(plist_soln, 4, chunk_dims_soln, error)
        call h5pset_deflate_f(plist_soln, 5, error) ! Gzip compression (0 = no compression, 9 = most compression)


        ! Create patch groups
        do p = 1,6 
            write(patch_name, '(A,I1)') 'Patch_', p
            call h5gcreate_f(file_id, trim(patch_name), patch_group_ids(p), error)

            ! Create data space for the solution arrays on each patch
            call h5screate_simple_f(4, dims_soln, soln_dspace_id, error, maxdims_soln)
            call h5dcreate_f(patch_group_ids(p), "Solution_Array", H5T_NATIVE_DOUBLE, &
                           soln_dspace_id, soln_dset_ids(p), error, plist_soln)
            call h5sclose_f(soln_dspace_id, error)

            ! Creat data space for coordinate arrays on each patch
            call h5screate_simple_f(2, dims_coords, coord_dspace_id, error)
            
            ! Save spherical coordinates on each patch
            call h5dcreate_f(patch_group_ids(p), "Coordinates_theta", H5T_NATIVE_DOUBLE, &
                           coord_dspace_id, coord_dset_id, error)
            call h5dwrite_f(coord_dset_id, H5T_NATIVE_DOUBLE, &
                          patches(p)%cgrid%coordinates_theta(1:Nx,1:Ny), dims_coords, error)
            call h5dclose_f(coord_dset_id, error)

            call h5dcreate_f(patch_group_ids(p), "Coordinates_phi", H5T_NATIVE_DOUBLE, &
                           coord_dspace_id, coord_dset_id, error)
            call h5dwrite_f(coord_dset_id, H5T_NATIVE_DOUBLE, &
                          patches(p)%cgrid%coordinates_phi(1:Nx,1:Ny), dims_coords, error)

            ! Close the data set and data space              
            call h5dclose_f(coord_dset_id, error)
            call h5sclose_f(coord_dspace_id, error)
        end do

        ! Close the solution property list
        call h5pclose_f(plist_soln, error)


        !############################################
        !# Create norm dataset
        !############################################

        dims_norm = (/3, 0 /)
        maxdims_norm = (/3_8, H5S_UNLIMITED_F /)
        chunk_dims_norm= (/ 3,buffer_size /)

        ! Create data space for the norm data
        call h5screate_simple_f(2, dims_norm, norm_dspace, error, maxdims_norm)

        call h5pcreate_f(H5P_DATASET_CREATE_F, plist_norm, error)
        call h5pset_chunk_f(plist_norm, 2, chunk_dims_norm, error)
        call h5pset_deflate_f(plist_norm, 6, error) 

        ! Create the norm dataset 
        call h5dcreate_f(file_id, "L2_Norm", H5T_NATIVE_DOUBLE, norm_dspace, l2norm_dset_id, error, plist_norm)

        ! Close the dataspace
        call h5sclose_f(norm_dspace, error)

        ! Close property list
        call h5pclose_f(plist_norm, error)


        ! Create data space for the norm data
        call h5screate_simple_f(2, dims_norm, norm_dspace, error, maxdims_norm)

        call h5pcreate_f(H5P_DATASET_CREATE_F, plist_norm, error)
        call h5pset_chunk_f(plist_norm, 2, chunk_dims_norm, error)
        call h5pset_deflate_f(plist_norm, 6, error) 

        ! Create the norm dataset 
        call h5dcreate_f(file_id, "H3_x_Norm", H5T_NATIVE_DOUBLE, norm_dspace, h3_x_norm_dset_id, error, plist_norm)

        ! Close the dataspace
        call h5sclose_f(norm_dspace, error)

        ! Close property list
        call h5pclose_f(plist_norm, error)


        ! Create data space for the norm data
        call h5screate_simple_f(2, dims_norm, norm_dspace, error, maxdims_norm)

        call h5pcreate_f(H5P_DATASET_CREATE_F, plist_norm, error)
        call h5pset_chunk_f(plist_norm, 2, chunk_dims_norm, error)
        call h5pset_deflate_f(plist_norm, 6, error) 

        ! Create the norm dataset 
        call h5dcreate_f(file_id, "H3_y_Norm", H5T_NATIVE_DOUBLE, norm_dspace, h3_y_norm_dset_id, error, plist_norm)

        ! Close the dataspace
        call h5sclose_f(norm_dspace, error)

        ! Close property list
        call h5pclose_f(plist_norm, error)


        !############################################
        !# Create entropy dataset
        !############################################

        dims_entropy = (/0 /)
        maxdims_entropy= (/H5S_UNLIMITED_F /)
        chunk_dims_entropy = (/ buffer_size /)

         ! Create data space for the entropy data
        call h5screate_simple_f(1, dims_entropy, entropy_dspace, error, maxdims_entropy)

        call h5pcreate_f(H5P_DATASET_CREATE_F, plist_entropy, error)
        call h5pset_chunk_f(plist_entropy, 1, chunk_dims_entropy, error)
        call h5pset_deflate_f(plist_entropy, 6, error) 

        ! Create the norm dataset 
        call h5dcreate_f(file_id, "entropy_Norm", H5T_NATIVE_DOUBLE, entropy_dspace, entropy_norm_dset_id, error, plist_entropy)

        ! Close the dataspace
        call h5sclose_f(entropy_dspace, error)

        ! Close property list
        call h5pclose_f(plist_entropy, error)


        !##################################################
        !# Create time dataset
        !##################################################
        
        dims_time = (/ 0 /)
        maxdims_time = (/ H5S_UNLIMITED_F /)
        chunk_dims_time = (/ buffer_size /)

        ! Create data space for the time data
        call h5screate_simple_f(1, dims_time, time_dspace, error, maxdims_time)

        call h5pcreate_f(H5P_DATASET_CREATE_F, plist_time, error)
        call h5pset_chunk_f(plist_time, 1, chunk_dims_time, error)
        call h5pset_deflate_f(plist_time, 6, error) 

        ! Create the time dataset (Note this is *not* in a group)
        call h5dcreate_f(file_id, "Time", H5T_NATIVE_DOUBLE, time_dspace, time_dset_id, error, plist_time)

        ! Close the dataspace
        call h5sclose_f(time_dspace, error)

        ! Close property list
        call h5pclose_f(plist_time, error)

        !##################################################
        !# Store Computational Grid
        !##################################################
        ! Create dataspace for computational grid - since each patch has the same comp coordinates, only save this once
        grid_dims = (/ int(Nx,8), int(Ny,8) /)
        call h5screate_simple_f(2, grid_dims, comp_grid_dspace_id, error)
        
        ! Create grid datasets, write data, then close dataset
        call h5dcreate_f(file_id, "x_coordinates", H5T_NATIVE_DOUBLE, comp_grid_dspace_id, &
                        comp_grid_dset_id, error)
        call h5dwrite_f(comp_grid_dset_id, H5T_NATIVE_DOUBLE, patches(1)%cgrid%coordinates_x(1:Nx,1:Ny), grid_dims, error)
        call h5dclose_f(comp_grid_dset_id, error)


        call h5dcreate_f(file_id, "y_coordinates", H5T_NATIVE_DOUBLE, comp_grid_dspace_id, &
                        comp_grid_dset_id, error)
        call h5dwrite_f(comp_grid_dset_id, H5T_NATIVE_DOUBLE, patches(1)%cgrid%coordinates_y(1:Nx,1:Ny), grid_dims, error)
        call h5dclose_f(comp_grid_dset_id, error)
        
        ! Close grid dataspace
        call h5sclose_f(comp_grid_dspace_id, error)


        !##################################################
        !# Store Radius
        !##################################################

        ! Create dataspace for radius
        call h5screate_simple_f(1, (/ 1_8 /), radius_dspace_id, error)
        
        ! Create radius dataset 
        call h5dcreate_f(file_id, "Radius", H5T_NATIVE_DOUBLE, radius_dspace_id, &
                        radius_dset_id, error)
        
        ! Write radius
        call h5dwrite_f(radius_dset_id, H5T_NATIVE_DOUBLE, R, (/ 1_8 /), error)
        
        ! Close datasets
        call h5dclose_f(radius_dset_id, error)
        call h5sclose_f(radius_dspace_id, error)


        !##################################################
        !# Store Auxiliary Parameters
        !##################################################
        ! Create vector with auxiliary quantities
        aux(1) = aux1
        aux(2) = aux2
        aux(3) = aux3

        ! Create dataspace for aux vector
        call h5screate_simple_f(1, (/ 3_8 /), aux_dspace_id, error)
        
        ! Create aux dataset 
        call h5dcreate_f(file_id, "Aux", H5T_NATIVE_DOUBLE, aux_dspace_id, &
                        aux_dset_id, error)
        
        ! Write aux vector 
        call h5dwrite_f(aux_dset_id, H5T_NATIVE_DOUBLE, aux, (/ 3_8 /), error)
        
        ! Close datasets
        call h5dclose_f(aux_dset_id, error)
        call h5sclose_f(aux_dspace_id, error)

    end subroutine initialise_hdf

    !####################################################
    !# Write solution buffer to HDF file
    !####################################################
    subroutine write_to_hdf(soln_buffer,time_buffer,l2norm_buffer,h3_x_norm_buffer,h3_y_norm_buffer,entropy_norm_buffer,buffer_count,Nx,Ny,Nvar)
        implicit none
        real(dp), dimension(:,:,:,:,:), intent(in) :: soln_buffer !(6, Nx, Ny, Nvar, buffer_count)
        real(dp), dimension(:), intent(in) :: time_buffer
        real(dp), dimension(:,:), intent(in) :: l2norm_buffer
        real(dp), dimension(:,:), intent(in) :: h3_x_norm_buffer
        real(dp), dimension(:,:), intent(in) :: h3_y_norm_buffer
        real(dp), dimension(:), intent(in) :: entropy_norm_buffer
        integer, intent(in) :: buffer_count, Nx, Ny, Nvar

        ! Local variables
        integer :: p, hstat
        integer(hsize_t), dimension(4) :: new_dims_soln, start_soln, count_soln
        integer(hsize_t), dimension(2) :: new_dims_norm, start_norm, count_norm
        integer(hsize_t), dimension(1) :: new_dims_time, start_time, count_time
        integer(hsize_t), dimension(1) :: new_dims_entropy, start_entropy, count_entropy
        integer(hid_t) :: memspace_soln, filespace_soln, memspace_time, filespace_time, &
                        memspace_norm, filespace_norm, memspace_entropy, filespace_entropy

        !############################
        !# Write Solution Data
        !###########################

        ! new_dims_soln  = (/ int(Nx,8), int(Ny,8), int(Nvar,8), int(nt_written + buffer_count,8) /) ! Append new data after the last set of buffered timesteps
        ! start_soln  = (/ 0_8, 0_8, 0_8,  int(nt_written,8) /)         
        ! count_soln  = (/ int(Nx,8), int(Ny,8), int(Nvar,8), int(buffer_count,8) /)
        
        ! ! Memory space must match buffer shape
        ! call h5screate_simple_f(4, count_soln, memspace_soln, error)

        ! do p = 1, 6
        !     ! Extend dataset
        !     call h5dset_extent_f(soln_dset_ids(p), new_dims_soln, error)

        !     ! Select region in file
        !     call h5dget_space_f(soln_dset_ids(p), filespace_soln, error)
        !     call h5sselect_hyperslab_f(filespace_soln, H5S_SELECT_SET_F, start_soln, count_soln, error)

        !     ! Write the whole (Nx, buffer_count) block
        !     call h5dwrite_f(soln_dset_ids(p), H5T_NATIVE_DOUBLE, soln_buffer(p,:,:,:,1:buffer_count), &
        !                     count_soln, error, memspace_soln, filespace_soln)

        !     call h5sclose_f(filespace_soln, error)
        ! end do

        ! call h5sclose_f(memspace_soln, error)


        !############################
        !# Write Norm Data
        !###########################
        new_dims_norm = (/ 3_8,int(nt_written + buffer_count,8) /)
        start_norm = (/ 0_8,int(nt_written,8) /)
        count_norm = (/ 3_8,int(buffer_count,8) /)

        ! Save L2 norm data
        call h5dset_extent_f(l2norm_dset_id, new_dims_norm, hstat)
        call h5dget_space_f(l2norm_dset_id, filespace_norm, hstat)
        call h5sselect_hyperslab_f(filespace_norm, H5S_SELECT_SET_F, start_norm, count_norm, hstat)

        call h5screate_simple_f(2, count_norm, memspace_norm, hstat)
        call h5dwrite_f(l2norm_dset_id, H5T_NATIVE_DOUBLE, l2norm_buffer(:,1:buffer_count), &
                        count_norm, hstat, mem_space_id=memspace_norm, file_space_id=filespace_norm)

        call h5sclose_f(memspace_norm, hstat)
        call h5sclose_f(filespace_norm, hstat)

        ! Save H3 x norm data
        call h5dset_extent_f(h3_x_norm_dset_id, new_dims_norm, hstat)
        call h5dget_space_f(h3_x_norm_dset_id, filespace_norm, hstat)
        call h5sselect_hyperslab_f(filespace_norm, H5S_SELECT_SET_F, start_norm, count_norm, hstat)

        call h5screate_simple_f(2, count_norm, memspace_norm, hstat)
        call h5dwrite_f(h3_x_norm_dset_id, H5T_NATIVE_DOUBLE, h3_x_norm_buffer(:,1:buffer_count), &
                        count_norm, hstat, mem_space_id=memspace_norm, file_space_id=filespace_norm)

        call h5sclose_f(memspace_norm, hstat)
        call h5sclose_f(filespace_norm, hstat)

        ! Save H3 y norm data
        call h5dset_extent_f(h3_y_norm_dset_id, new_dims_norm, hstat)
        call h5dget_space_f(h3_y_norm_dset_id, filespace_norm, hstat)
        call h5sselect_hyperslab_f(filespace_norm, H5S_SELECT_SET_F, start_norm, count_norm, hstat)

        call h5screate_simple_f(2, count_norm, memspace_norm, hstat)
        call h5dwrite_f(h3_y_norm_dset_id, H5T_NATIVE_DOUBLE, h3_y_norm_buffer(:,1:buffer_count), &
                        count_norm, hstat, mem_space_id=memspace_norm, file_space_id=filespace_norm)

        call h5sclose_f(memspace_norm, hstat)
        call h5sclose_f(filespace_norm, hstat)

        !############################
        !# Write Entropy Data
        !###########################
        new_dims_entropy = (/ int(nt_written + buffer_count,8) /)
        start_entropy  = (/ int(nt_written,8) /)
        count_entropy  = (/ int(buffer_count,8) /)

        ! Save entropy norm data
        call h5dset_extent_f(entropy_norm_dset_id, new_dims_entropy, hstat)
        call h5dget_space_f(entropy_norm_dset_id, filespace_entropy, hstat)
        call h5sselect_hyperslab_f(filespace_entropy, H5S_SELECT_SET_F, start_entropy, count_entropy, hstat)

        call h5screate_simple_f(1, count_entropy, memspace_entropy, hstat)
        call h5dwrite_f(entropy_norm_dset_id, H5T_NATIVE_DOUBLE, entropy_norm_buffer(1:buffer_count), &
                        count_entropy, hstat, mem_space_id=memspace_entropy, file_space_id=filespace_entropy)

        call h5sclose_f(memspace_entropy, hstat)
        call h5sclose_f(filespace_entropy, hstat)
        
        !############################
        !# Write Time Data
        !###########################
        new_dims_time = (/ int(nt_written + buffer_count,8) /)
        start_time  = (/ int(nt_written,8) /)
        count_time  = (/ int(buffer_count,8) /)

        call h5dset_extent_f(time_dset_id, new_dims_time, hstat)
        call h5dget_space_f(time_dset_id, filespace_time, hstat)
        call h5sselect_hyperslab_f(filespace_time, H5S_SELECT_SET_F, start_time, count_time, hstat)

        call h5screate_simple_f(1, count_time, memspace_time, hstat)
        call h5dwrite_f(time_dset_id, H5T_NATIVE_DOUBLE, time_buffer(1:buffer_count), &
                        count_time, hstat, mem_space_id=memspace_time, file_space_id=filespace_time)

        call h5sclose_f(memspace_time, hstat)
        call h5sclose_f(filespace_time, hstat)


        ! Advance the write pointer
        nt_written = nt_written + buffer_count

    end subroutine write_to_hdf


    !####################################################
    !# Close HDF File
    !####################################################
    subroutine close_hdf()
        implicit none
        integer :: p
    
        ! Close all datasets
        do p = 1, 6
            call h5dclose_f(soln_dset_ids(p), error)
            call h5gclose_f(patch_group_ids(p), error)
        end do

        ! Close norm datasets
        call h5dclose_f(l2norm_dset_id, error)
        call h5dclose_f(h3_x_norm_dset_id, error)
        call h5dclose_f(h3_y_norm_dset_id, error)
        call h5dclose_f(entropy_norm_dset_id, error)

        ! Close time dataset
        call h5dclose_f(time_dset_id, error)
        
        ! Close the file
        call h5fclose_f(file_id, error)
        
        ! Close the Fortran interface
        call h5close_f(error)

    end subroutine close_hdf


end module hdf5_IO_mod