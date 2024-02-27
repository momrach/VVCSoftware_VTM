import numpy as np

def crop_yuv(input_filename, output_filename, original_width, original_height, new_width, new_height):
    # Open the original and output files
    with open(input_filename, 'rb') as infile, open(output_filename, 'wb') as outfile:
        # Calculate the sizes of the Y, U, and V components
        y_size = original_width * original_height
        uv_size = (original_width // 2) * (original_height // 2)
        
        # Loop over each frame in the input file
        while True:
            # Read the Y component
            y = np.fromfile(infile, dtype=np.uint8, count=y_size)
            if y.size < y_size:
                break  # Break if we did not get enough data for a full frame
            
            # Crop the Y component
            y = y.reshape((original_height, original_width))[:new_height, :new_width]
            
            # Read and crop the U component
            u = np.fromfile(infile, dtype=np.uint8, count=uv_size).reshape((original_height // 2, original_width // 2))[:new_height // 2, :new_width // 2]
            
            # Read and crop the V component
            v = np.fromfile(infile, dtype=np.uint8, count=uv_size).reshape((original_height // 2, original_width // 2))[:new_height // 2, :new_width // 2]
            
            # Write the cropped frames to the output file
            y.tofile(outfile)
            u.tofile(outfile)
            v.tofile(outfile)

# Example usage
input_filename = 'BQTerrace_1920x1024_60.yuv'
output_filename = 'BQTerrace_960x512_60.yuv'
original_width = 1920
original_height = 1024
new_width = 960
new_height = 512

crop_yuv(input_filename, output_filename, original_width, original_height, new_width, new_height)
