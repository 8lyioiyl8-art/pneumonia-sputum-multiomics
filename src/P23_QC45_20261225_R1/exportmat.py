exec(open("core.py").read())
np.save("early.npy",pd.read_pickle("upstream.pkl").loc[nm.index,nm.columns].to_numpy(dtype=float))
print('early saved')
