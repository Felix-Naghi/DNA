"""Train the production CTC net (GPU) used by Parts 4-9."""
from .common import env_info, log
from .ctc import train_ctc

if __name__ == "__main__":
    log("environment: " + str(env_info()))
    net, dev = train_ctc(n_train=30000, n_val=1200, w=4, epochs=140,
                         batch=128, lr=2.5e-3, hidden=128, read_len=120,
                         tag="v3")
    log(f"CTC net trained on {dev}")
